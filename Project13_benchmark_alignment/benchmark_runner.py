"""Public orchestration of frozen-input, four-method alignment benchmarks."""

import json
import os
import time
from datetime import datetime
from pathlib import Path
import random
import subprocess
import sys
from tempfile import TemporaryDirectory

from .adapters.normalize import compare_records, site_key
from .config import BenchmarkConfig, METHODS, PROJECT_ROOT
from .realdata import site_type_counts

from .utils import read_json, write_csv, sha256, summarize, prepare_files


def measure_process(command, work, timeout):
    """Sample simultaneous RSS of worker + all descendants from an external monitor."""
    import psutil

    (work / "measurement.done").unlink(missing_ok=True)
    with (
        (work / "stdout.txt").open("w") as stdout,
        (work / "stderr.txt").open("w") as stderr,
    ):
        started = time.perf_counter()
        process = subprocess.Popen(
            command,
            cwd=PROJECT_ROOT,
            stdout=stdout,
            stderr=stderr,
            env={**os.environ, "PYTHONHASHSEED": "0"},
            start_new_session=True,
        )
        parent = psutil.Process(process.pid)
        peak, samples = 0, 0
        try:
            while process.poll() is None:
                if time.perf_counter() - started > timeout:
                    raise TimeoutError(f"Measurement timed out: {work}")
                if (work / "measurement.done").exists():
                    time.sleep(0.002)
                    continue
                try:
                    members = [parent] + parent.children(recursive=True)
                except psutil.NoSuchProcess:
                    members = []
                rss = 0
                for member in members:
                    try:
                        rss += member.memory_info().rss
                    except (psutil.NoSuchProcess, psutil.AccessDenied):
                        pass
                peak, samples = max(peak, rss), samples + 1
                time.sleep(0.002)
            if process.returncode:
                raise RuntimeError(
                    f"Worker failed ({process.returncode}):\n"
                    + (work / "stderr.txt").read_text()
                )
        except BaseException:
            try:
                for member in parent.children(recursive=True):
                    member.kill()
            except psutil.NoSuchProcess:
                pass
            process.kill()
            process.wait()
            raise
    return {
        "peak_tree_rss_sampled_mib": peak / 1024**2,
        "memory_samples": samples,
        "process_wall_seconds": time.perf_counter() - started,
    }


class BenchmarkRunner:
    """Prepare once, then measure new search implementations on identical inputs."""

    def __init__(self, config=None):
        self.config = config or BenchmarkConfig()

    def prepare(self, suite):
        from .simulation import prepare_simulation
        from .realdata import prepare_real

        root = self.config.data_root / suite
        if suite == "simulation":
            return prepare_simulation(root, self.config.seeds)
        return prepare_real(root)

    def repetitions(self, suite, case, method):
        if suite == "real":
            return self.config.real_repeats
        if case["group"] == "parameters" and method in ("swoffinder", "blast"):
            return self.config.external_repeats
        return self.config.repeats

    def run(self, suite="simulation", label=None, limit=None):
        """Measure frozen inputs and save one final CSV; discard temporary tool files."""
        from .guidance_sweeps import scoped_metrics

        cfg = self.config
        data = cfg.data_root / suite
        cases = read_json(data / "cases.json")["cases"]
        if limit is not None:
            cases = cases[:limit]
        # Verify frozen inputs before measuring a new implementation.
        for case in cases:
            if sha256(data / case["input"]) != case["sha256"]:
                raise ValueError(f"Frozen input changed: {case['input']}")
        label = label or datetime.now().strftime("%Y%m%d_%H%M%S")
        out = cfg.results_root / label / f"{suite}.csv"
        if out.exists():
            raise ValueError(f"Result already exists; choose a new label: {out}")
        rows = []
        for number, case in enumerate(cases, 1):
            source = data / case["input"]
            payload = read_json(source)
            with TemporaryDirectory(prefix="project13_benchmark_") as temporary:
                folder = Path(temporary)
                counts = prepare_files(payload, folder / "prepared")
                budgets = {
                    method: self.repetitions(suite, case, method) for method in METHODS
                }
                measured = {}
                for repeat in range(max(budgets.values())):
                    methods = [method for method in METHODS if repeat < budgets[method]]
                    random.Random(f"{case['name']}|{repeat}|fourway").shuffle(methods)
                    for method in methods:
                        work = folder / f"{method}_r{repeat}"
                        work.mkdir(parents=True, exist_ok=True)
                        command = [
                            sys.executable,
                            "-m",
                            "Project13_benchmark_alignment.worker",
                            "--input",
                            str(source.resolve()),
                            "--prepared",
                            str((folder / "prepared").resolve()),
                            "--work",
                            str(work.resolve()),
                            "--method",
                            method,
                            "--tool",
                            str(cfg.swoffinder.resolve()),
                            "--java",
                            cfg.java,
                            "--blast-bin",
                            str(cfg.blast_bin.resolve()),
                        ]
                        print(
                            f"[{number}/{len(cases)}] {case['name']} / {method} / repeat {repeat+1}",
                            flush=True,
                        )
                        monitor = measure_process(command, work, cfg.timeout)
                        measured[(method, repeat)] = {
                            **read_json(work / "result.json"),
                            **monitor,
                        }
                gold = measured[("exhaustive", 0)]["records"]
                gold_sites = {site_key(record) for record in gold}
                gap_free = {
                    site_key(record) for record in gold if record["kind"] == "gap_free"
                }
                bulge_only = gold_sites - gap_free
                reference_digest = measured[("exhaustive", 0)][
                    "native_full_hits_digest"
                ]
                equal = all(
                    result["native_full_hits_digest"] == reference_digest
                    for (method, _), result in measured.items()
                    if method in ("indexed", "exhaustive")
                )
                if not equal:
                    raise ValueError(
                        f"Indexed/exhaustive full-hit discrepancy: {case['name']}"
                    )
                for (method, repeat), result in sorted(measured.items()):
                    found = {site_key(record) for record in result["records"]}
                    metrics = compare_records(result["records"], gold)
                    metrics.update(
                        bulge_only_reference_sites=len(bulge_only),
                        bulge_only_tp_sites=len(bulge_only & found),
                        bulge_only_site_recall=(
                            len(bulge_only & found) / len(bulge_only)
                            if bulge_only
                            else None
                        ),
                    )
                    categories = (
                        {
                            f"{item['site_type']}_{key}": value
                            for item in site_type_counts(gold, result["records"])
                            for key, value in item.items()
                            if key != "site_type"
                        }
                        if suite == "real"
                        else {}
                    )
                    rows.append(
                        dict(
                            case=case["name"],
                            method=method,
                            repeat=repeat,
                            seed=case["seed"],
                            input_sha256=case["sha256"],
                            **counts,
                            **{
                                k: v
                                for k, v in result.items()
                                if k not in ("method", "records", "commands", "raw")
                            },
                            **metrics,
                            **scoped_metrics(payload, gold, result["records"]),
                            pam_sites_per_kb=1000 * counts["pam_sites"] / counts["dna_bp"],
                            **categories,
                            indexed_equals_exhaustive=equal,
                        )
                    )
        if suite == "simulation":
            by_case = {case["name"]: case for case in cases}
            expanded = [
                dict(row, suite=suite, **membership)
                for row in rows
                for membership in by_case[row["case"]]["memberships"]
            ]
            rows = summarize(expanded)
            for row in rows:
                row["indexed_equals_exhaustive"] = True
        else:
            rows[0]["loci_json"] = json.dumps(
                read_json(data / "selected_loci.json"), separators=(",", ":")
            )
            rows[0]["species_tree_newick"] = (
                (data / "species_tree.selected.nw").read_text().strip()
            )
        write_csv(out, rows)
        return out

    def plot(self, suite, results, image=None, panel_c=None):
        if suite == "simulation":
            from .plots.simulation import plot
            return plot(Path(results), Path(image) if image else None, panel_c_results=panel_c)
        else:
            from .plots.realdata import plot
        return plot(
            Path(results), Path(image) if image else None, self.config.data_root / suite
        )

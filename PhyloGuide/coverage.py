"""Draw candidate coverage on the input tree using only the standard library."""
import csv
from html import escape
import json
from pathlib import Path

from Project13_generating.tree import leaf_names, parse_newick


def walk_tree(node):
    yield node
    for child in node.children:
        yield from walk_tree(child)

TARGET_LABELS = {
    "exact": "Exact target", "approximate": "Mismatch / bulge",
    "unscored": "Target: CFD unknown", "none": "No target hit",
}
def coverage_data(result):
    """Use scoring's selected sites and preserve unknown CFD evidence."""
    species = {}
    for row in result.species_scores:
        status = "exact" if row.exact_target_covered else (
            "approximate" if row.target_site_count else "none")
        species[row.guide_id, row.species_id] = dict(
            species=row.species_id, scope=row.species_scope, target_status=status,
            target_cfd=row.target_sum if row.species_scope == "wanted" else row.scope_sum,
            other_sites=row.non_target_gene_site_count, other_cfd=row.non_target_gene_sum,
            unknown_cfd=False,
        )
    for site in result.alignments:
        if site.cfd_result.cfd is None and site.species_scope != "excluded":
            row = species[site.hit.guide_id, site.hit.species_id]
            row["unknown_cfd"] = True
            if row["target_status"] == "none" and (site.is_eligible_target or site.is_scope_site):
                row["target_status"] = "unscored"
    incomplete = set(result.run["unsupported_guide_ids"])
    return [dict(
        guide_id=score.features.guide_id, sequence=score.features.guide_seq,
        rank=score.final_rank, F=score.final_score,
        complete=score.features.guide_id not in incomplete,
        **{name: getattr(score.features, name) for name in "CTSI"},
        species={s: species[score.features.guide_id, s]
                 for s in (*result.run["target_definition"]["wanted_species"],
                           *result.run["target_definition"]["unwanted_species"])},
    ) for score in result.guides]


def tree_svg(tree, task, guide):
    """Draw the tree with wanted species and rank one highlighted in red."""
    tips = [node for node in walk_tree(tree) if node.is_leaf]
    wanted = set(task["wanted_species"])
    positions = {}
    rows = {tip.name: 164 + 42*i for i, tip in enumerate(tips)}
    def position(node, depth=0):
        for child in node.children:
            position(child, depth+1)
        y = rows[node.name] if node.is_leaf else sum(positions[id(c)][1] for c in node.children)/len(node.children)
        positions[id(node)] = (depth, y)
    position(tree)
    depth = max(d for d, y in positions.values()) or 1
    column = 300 + max(110, max(len(t.name) for t in tips)*10)
    width, height = column+800, 152+42*len(tips)
    parts = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}" role="img" aria-label="Guide coverage on species tree">',
             '<style>text{font:17px Arial,sans-serif}.small{font-size:13px}.wanted{fill:red;font-weight:bold}</style>',
             f'<text id="guide-rank" x="24" y="38" style="font-size:28px;font-weight:bold;fill:{"red" if guide["rank"] == 1 else "black"}">Rank {guide["rank"]}</text>',
             f'<text id="guide-title" x="170" y="38" style="font-size:22px;font-weight:bold">{escape(guide["guide_id"])} | {escape(guide["sequence"])}</text>',
             f'<text x="{width-24}" y="38" text-anchor="end"><tspan class="wanted">W={len(wanted)}</tspan> | U={len(task["unwanted_species"])}</text>',
             f'<text id="guide-score" x="24" y="78">F = {guide["F"]:.6g} | C={guide["C"]:.4g} T={guide["T"]:.4g} S={guide["S"]:.4g} I={guide["I"]:.4g}{" | Partial CFD" if not guide["complete"] else ""}</text>']
    for x, label in [(24, "Tree / species"), (column, "Target match"),
                     (column+210, "T / S site sum"), (column+365, "Other-gene sites"),
                     (column+550, "I site sum"), (column+690, "CFD")]:
        parts.append(f'<text x="{x}" y="124" style="font-weight:bold">{label}</text>')
    parts.append(f'<path d="M24,136 H{width-24}" stroke="black"/>')
    def draw(node):
        d, y = positions[id(node)]
        x = 24 + d*230/depth
        for child in node.children:
            cd, cy = positions[id(child)]
            cx = 24 + cd*230/depth
            color = "red" if leaf_names(child) <= wanted else "black"
            parts.append(f'<path d="M{x},{y} V{cy} H{cx}" fill="none" stroke="{color}" stroke-width="2"/>')
            draw(child)
        if node.is_leaf:
            group = "W" if node.name in wanted else "U"
            parts.append(f'<text x="272" y="{y+6}" class="{"wanted" if group == "W" else ""}">{escape(node.name)} [{group}]</text>')
        else:
            parts.append(f'<text x="{x+3}" y="{y-7}" class="small">{escape(node.name)}</text>')
    draw(tree)
    for index, tip in enumerate(tips):
        y, row = rows[tip.name], guide["species"][tip.name]
        for name, offset, value in [
            ("target", 0, TARGET_LABELS[row["target_status"]]),
            ("target-sum", 210, f'{row["target_cfd"]:.5g}'),
            ("other-count", 365, row["other_sites"]),
            ("other-sum", 550, f'{row["other_cfd"]:.5g}'),
            ("unknown", 690, "Partial" if row["unknown_cfd"] else "Known"),
        ]:
            parts.append(f'<text id="{name}-{index}" x="{column+offset}" y="{y+6}">{value}</text>')
    parts.append('</svg>')
    return "\n".join(parts)


def plot_coverage(tree_path, result, output_dir="coverage"):
    """Write an offline guide selector, the top guide's SVG and source rows."""
    tree = parse_newick(Path(tree_path).read_text(encoding="utf-8-sig"))
    task = result.run["target_definition"]
    guides = coverage_data(result)
    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=True)
    with (output / "species_coverage.tsv").open("w", encoding="utf-8", newline="") as handle:
        fields = ["guide_id", "species", "scope", "target_status", "target_cfd", "other_sites", "other_cfd", "unknown_cfd"]
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(dict(guide_id=g["guide_id"], **row) for g in guides for row in g["species"].values())
    if not guides:
        (output / "coverage.html").write_text("<!doctype html><html lang=en><meta charset=utf-8><title>Guide coverage</title><p>No candidate guides.</p></html>", encoding="utf-8")
        return output / "coverage.html"
    svg = tree_svg(tree, task, guides[0])
    (output / "top_guide.svg").write_text(svg, encoding="utf-8")
    options = "".join(f'<option value="{i}">Rank {g["rank"]}: {escape(g["guide_id"])} | F={g["F"]:.5g}</option>' for i, g in enumerate(guides))
    payload = json.dumps(dict(guides=guides, tips=[n.name for n in walk_tree(tree) if n.is_leaf],
                              labels=TARGET_LABELS)).replace("<", "\\u003c")
    page = '''<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>PhyloGuide candidate coverage</title><style>
body{margin:16px;color:black;background:white;font:17px Arial,sans-serif}
select,button{margin:0 8px;padding:7px;color:black;background:white;border:1px solid black;font:inherit}
#chart{overflow:auto;margin-top:16px}
</style></head><body>
<label for="guide">Candidate</label><select id="guide">OPTIONS</select><button id="download">Download SVG</button>
<div id="chart">SVG</div>
<script type="application/json" id="coverage-data">PAYLOAD</script><script>
const data=JSON.parse(document.getElementById('coverage-data').textContent);
const selector=document.getElementById('guide');
function update(){
  const g=data.guides[Number(selector.value)];
  const rank=document.getElementById('guide-rank');rank.textContent='Rank '+g.rank;rank.style.fill=g.rank===1?'red':'black';
  document.getElementById('guide-title').textContent=g.guide_id+' | '+g.sequence;
  document.getElementById('guide-score').textContent='F = '+g.F.toPrecision(6)+' | '+['C','T','S','I'].map(k=>k+'='+g[k].toPrecision(4)).join(' ')+(g.complete?'':' | Partial CFD');
  data.tips.forEach((s,i)=>{
    const row=g.species[s];
    document.getElementById('target-'+i).textContent=data.labels[row.target_status];
    document.getElementById('target-sum-'+i).textContent=row.target_cfd.toPrecision(5);
    document.getElementById('other-count-'+i).textContent=row.other_sites;
    document.getElementById('other-sum-'+i).textContent=row.other_cfd.toPrecision(5);
    document.getElementById('unknown-'+i).textContent=row.unknown_cfd?'Partial':'Known';
  });
}
selector.addEventListener('change',update);
document.getElementById('download').addEventListener('click',()=>{
  const svg=document.querySelector('#chart svg');
  const url=URL.createObjectURL(new Blob([new XMLSerializer().serializeToString(svg)],{type:'image/svg+xml'}));
  const link=document.createElement('a');link.href=url;link.download=data.guides[Number(selector.value)].guide_id+'_coverage.svg';link.click();URL.revokeObjectURL(url);
});
update();
</script></body></html>'''
    page = page.replace("OPTIONS", options).replace("SVG</div>", svg+"</div>").replace("PAYLOAD", payload)
    (output / "coverage.html").write_text(page, encoding="utf-8")
    return output / "coverage.html"

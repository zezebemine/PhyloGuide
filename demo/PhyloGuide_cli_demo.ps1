$root = "demo/outcomes/cli"
$dataset = Join-Path $root "generated"
$run = Join-Path $root "run"
$rescored = Join-Path $root "rescored"

python -m PhyloGuide generate --preset v0 --seed 13 --out $dataset
python -m PhyloGuide run --dataset $dataset --scope wanted --out $run
python -m PhyloGuide score --search-dir $run --task (Join-Path $run "task.json") --out $rescored

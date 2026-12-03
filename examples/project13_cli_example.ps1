$root = "examples/outcomes/cli"
$dataset = Join-Path $root "generated"
$run = Join-Path $root "run"
$rescored = Join-Path $root "rescored"

python -m project13_ui generate --preset v0 --seed 13 --out $dataset
python -m project13_ui run --dataset $dataset --scope wanted --out $run
python -m project13_ui score --search-dir $run --task (Join-Path $run "task.json") --out $rescored

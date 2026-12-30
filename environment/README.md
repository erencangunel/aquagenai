# Environments

| File | Stage it serves |
|---|---|
| `part1-annotation-and-comparative.yml` | Part 1 stages 0–7: the six annotation tools, OrthoFinder, aggregation, exploratory analysis, statistics (conda env name `aquagenai-bio`) |
| `part1-ml-and-esm2-cpu.yml` | Part 1 machine-learning side and the abandoned CPU ESM-2 route (conda env name `aquagenai-ml`) |
| `part2-phase1-and-phase2-gpu-requirements.txt` | Part 2 Phase 1 and Phase 2, GPU venv |

Both YAML files are the exported environments, unedited except for the path scrub. The conda
`name:` field inside each file is the original environment name.

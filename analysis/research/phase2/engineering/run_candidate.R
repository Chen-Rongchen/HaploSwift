# 与 run_core.R 使用相同位置参数，候选接入只在本进程生效。
root <- Sys.getenv("HAPLOSWIFT_ROOT")
source(file.path(root, "analysis/research/phase2/engineering/load.R"))
source(file.path(root, "analysis/scripts/run_core.R"))

source("./src/utilities.R")
prepEnv()

parser <- ArgumentParser(description="file i/o for oading counts data")
parser$add_argument('-f', '--filestem', type='character', nargs=1, help='stem where DEG results live')
parser$add_argument('-m', '--model', type='character', nargs=1, help='model to use')

args        <- parser$parse_args()
filestem    <- args$f
model       <- readtxt(args$m)

cytokines <- getCytokines()

single_data <- read.csv(file=glue("~/data/PLSDA/single_stim_predictions_{model}.csv"),
                        row.names=1)
repol_data <- read.csv(file=glue("~/data/PLSDA/repol_predictions_{model}.csv"),
                       row.names=1)

test <- max(single_data)

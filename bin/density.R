#!/usr/bin/env Rscript
#wrap_lm.R
#  Simple wrapper around use of R's density function
# 0.02 John Calley 9/15/2105
#     --Changed output column 'slope' to 'slopes' to match what Suntara did
#     and hence fit seemlessly into Adam's expectations.
# 0.01 John Calley 8/24/2105
#    --Hacked out of some of Suntara's and Brian Denton's Mapper.R script from
#    their RNASeq QC analysis code.
#
#Expect three command line arguments: InFn, OutFn, and mode
# mode is 's' for sample wise and 't' for transcript wise density
library(plyr, quietly = TRUE)


args <- commandArgs( trailingOnly = TRUE )
in_fn <- args[1]
out_fn <- args[2]
mode <- args[3]

in_columns <- c('sample', 'transcript', 'slope', 'error', 'pvalue')
in_col_classes <- c('factor', 'factor', 'numeric', 'NULL', 'NULL')
slopes_errors_and_pvals <- read.table(in_fn, header=FALSE, sep="\t",
                                      col.names=in_columns, colClasses=in_col_classes)

#We can't reasonably compute densities unless we have enough data
#Currently we require at least 10 datapoints before we try anything
min_slopes <- 10

get_slope_density <- function(df) {
   if (nrow(df) > min_slopes) {
       d <- density(df$slope)
       density_df <- data.frame(slopes = d$x, density = d$y)
   }
}

if (mode == 's') {
    sample_slope_density <- ddply(slopes_errors_and_pvals, .(sample), get_slope_density)
    write.table(format(sample_slope_density, digits=4), file=out_fn, sep="\t", row.names=FALSE, quote=FALSE)
} else if (mode == 't') {
    xscript_slope_density <- ddply(slopes_errors_and_pvals, .(transcript), get_slope_density)
    write.table(format(xscript_slope_density, digits=4), file=out_fn, sep="\t", row.names=FALSE, quote=FALSE)
}  else {
    stop("Bad mode value: Expected 's' or 't'")
}

quit()

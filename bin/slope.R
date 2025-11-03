#!/usr/bin/env Rscript
#wrap_slope.R
#  Simple wrapper around use of R's linear modeling package lm for 3p bias
#  testng.
# 0.03 John Calley 10/2/2105
#    --Fixed an even rarer crash where there are no results at all.
# 0.02 John Calley 10/2/2105
#    --Fixed a rare crash in slope_err_pval when the summary had missing
#    values.
# 0.01 John Calley 8/24/2105
#    --Hacked out of some of Suntara's and Brian Denton's Mapper.R script from
#    their RNASeq QC analysis code.
#
#Expect three command line arguments: InFn, OutFn, min_max_cnts
#There is also an optional fourth argument. if 1, the first and last positions
#will be ignored.
library(plyr, quietly = TRUE)


args <- commandArgs( trailingOnly = TRUE )
in_fn <- args[1]
out_fn <- args[2]
min_max_cnts <- args[3]
#If there is a fourth argument of '1' it is telling us to
#suppress counts in the first and last positions.
if (length(args) > 3 && args[4] == 1) {
    suppress_ends = TRUE
} else {
    suppress_ends = FALSE
}

raw_3p_columns <- c('sample', 'transcript', 'gene', 't_len', 'len_class',
                   'max_count', 'position', 'count', 'scaled_count', 'exp_bin')
raw_3p_col_classes <- c('factor', 'factor', rep('NULL', 3),
                        rep('integer', 3), 'NULL', 'NULL')

#In order to suppress ends, we need to know the indices of the first and last
#positions. We read the first 1000 lines of the file and find the min and max
#positions in order to determine this.
if (suppress_ends) {
    test_df  <- read.table(in_fn, header=FALSE, sep="\t", fill=TRUE, nrows=1000,
                           col.names=raw_3p_columns, colClasses=raw_3p_col_classes)
    first_pos = min(test_df$position)
    last_pos  = max(test_df$position)
}

raw_3p <- read.table(in_fn, header=FALSE, sep="\t", fill=TRUE,
                    col.names=raw_3p_columns, colClasses=raw_3p_col_classes)
raw_3p <- subset(raw_3p, max_count >= min_max_cnts)
raw_3p$max_count <- NULL
if (suppress_ends) {
    raw_3p <- subset(raw_3p, position == first_pos|position == last_pos);
}

lmf=function (df) lm(log2(count+1)~position,data=df)

#The '.' before the parentheses here is a plyr package defined function that I
#do not fully understand. It apparently results in passing in a reference to
#the named variables rather than their values.
fit_models <- dlply(raw_3p,.(sample,transcript),lmf)

#The slope p-value is the 4th entry in the second row of the coefficients
#array. The slope is the first entry in the second row, stderr is the second
#slope_err_pval <- function(model) suppressWarnings( summary(model)$coefficient[2,c(1,2,4)] )
slope_err_pval <- function(model) {
                     res = summary(model)$coefficient
                     if (nrow(res) >= 2 && ncol(res) >= 4) {
                         res[2,c(1,2,4)]
                     } else {
                         NULL
                     }
                  }
slopes_errors_and_pvals=ldply(fit_models,slope_err_pval)
#Rarely we'll get a data set which is so fragmentary that we get no
#information. Avoid having this die on us. Just produce no results.
# If the data frame is empty (no rows), create an empty data frame with the proper columns
if (nrow(slopes_errors_and_pvals) == 0) {
    slopes_errors_and_pvals <- data.frame(sample=character(0),
                                          transcript=character(0),
                                          slope=double(0),
                                          error=double(0),
                                          pvalue=double(0))
}

# Now, assign column names safely
colnames(slopes_errors_and_pvals) <- c('sample', 'transcript', 'slope', 'error', 'pvalue')

# Write the table (with headers) even if it has no rows
write.table(slopes_errors_and_pvals, file=out_fn, sep="\t", row.names=FALSE, quote=FALSE)

quit()

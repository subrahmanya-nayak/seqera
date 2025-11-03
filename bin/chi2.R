#
#chi2.R
#  Simple wrapper around use of R's chi-squared test to tst for even
#  distribution in transcript counts.
#
#Revision History:
# 0.04 John Calley 11/19/2015
#    --Fixed another rare crash due to lackof data.
# 0.03 John Calley 11/4/2015
#    --Removed some duplicate lines and fixed a rare crash when there is no data
#    at all to report.
# 0.02 John Calley 9/1/2015
#    --I can end up with 0 counts for all positions after I trim the ends if
#    the suppress_ends option is set. This leads to an error. It's a warning
#    and no chi2 value is generated anyway if any count is < 5, so I can just
#    subset for any value < 5 and get rid of the error and warning at the same
#    time. I would like to put some sort of warning in the output for these
#    cases, but for now there is simply no result. We should catch this at a
#    higher level.
library(plyr, quietly = TRUE)


args <- commandArgs( trailingOnly = TRUE )
in_fn <- args[1]
out_fn <- args[2]
#If there is a third argument of '1' it is telling us to
#suppress counts in the first and last positions.
if (length(args) > 2 && args[3] == 1) {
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
if (suppress_ends) {
    raw_3p <- subset(raw_3p, position == first_pos|position == last_pos);
}


#I want to do a chiSquare test for even distribution across the positions
#for the sum of all counts (from all samples) for each transcript
agg_counts <- aggregate(raw_3p$count, by=list(transcript=raw_3p$transcript,pos=raw_3p$position), FUN=sum)
#I'm using log2 of counts because when I use raw counts everything seems to be
#significant. When I use log2 most are not significant but some are. Not the
#best of reasons...
agg_counts$log2_count = log2(agg_counts$x + 1)

#If the expected value in any cell is < 5 the test's assumptions
#are violated, chi2 assumptions are violated.
cs_f <- function (df) {
      if (all(df$log2_count >= 5) && nrow(df) > 3) {         
          chisq.test(df$log2_count)$p.value 
      } else {
          #I don't know why this warning message is duplicated on output.
          #We get no results in our final table when this happens.
          warning (paste("One or more summary log2 counts for ", df$transcript, " is < 5\n"))
          NULL
      }
}
chisq_by_transcript <- ddply(agg_counts, .(transcript),cs_f)
#warnings()
if (ncol(chisq_by_transcript) > 0) {
    colnames(chisq_by_transcript) <-c('transcript', 'Xsqr_pvalue')
    write.table(format(chisq_by_transcript, digits=4),file=out_fn,sep="\t",row.names=FALSE, quote=FALSE)
}
quit()
#Abortive try at using ANOVA
#aov_f <- function (df) {
#    aov(count ~ position + Error(sample/position), data=df)
#}
#aov_by_transcript <- dlply(raw_3p, .(transcript),aov_f)
#print (aov_by_transcript)
#str(aov_by_transcript)
#colnames(aov_by_transcript) <-c('transcript', 'aov_pvalue')


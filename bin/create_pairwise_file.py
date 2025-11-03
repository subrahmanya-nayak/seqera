#!/usr/bin/env python3

import os
import sys
import argparse
from itertools import combinations

parser = argparse.ArgumentParser()
parser.add_argument('-quant', type = str)
args = parser.parse_args()

fin = open(args.quant, "r")
test_lst =[]
for row in fin:
    x = row.strip().split('\t')
    if x[2] not in test_lst:
        test_lst.append(x[2])

res = list(combinations(test_lst, 2))
fout = open("pdist/input/set.0", "a")
for x in res:
    y = "\t".join(x)
    fout.write(y+'\n')

fout.close()


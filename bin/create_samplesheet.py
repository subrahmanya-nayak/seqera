#!/usr/bin/env python3

import sys
import os
import csv
import argparse
from pathlib import Path

parser = argparse.ArgumentParser()
parser.add_argument('-path', type = str)
parser.add_argument('-out', type = str)
parser.add_argument('-meta', type = str)
args = parser.parse_args()

## Modify the fastq file names in proper format and create new samplesheet
outpath = args.out
fileList = os.listdir(args.path)
samples = []
for files in fileList:
    if 'fq.gz' in files:
        sample = '_'.join(files.split('_')[:-1])
        if '_001' in files:
            sample = sample.replace('_R1_001','')
            sample = sample.replace('_R2_001','')
            if '_R1_001' in files:
                os.rename(files, files.replace('_R1_001','').replace('read1','R1_001').replace('__','_'))
            elif '_R2_001' in files:
                os.rename(files, files.replace('_R2_001','').replace('read2','R2_001').replace('__','_'))
        else:
            sample = sample.replace('_R1_','_')
            sample = sample.replace('_R2_','_')
            if '_R1' in files:
                os.rename(files, files.replace('_R1','').replace('read1','R1').replace('__','_'))
            elif '_R2' in files:
                os.rename(files, files.replace('_R2','').replace('read2','R2').replace('__','_'))

        if sample not in samples:
            samples.append(sample.replace('__','_'))

newfileList = os.listdir(args.path)
rows = []
for sam in samples:
    ele = []
    for file in newfileList:
        if 'fq.gz' in file:
            if sam in file:
                if file not in ele:
                    ele.append(outpath+file)
                    ele.sort()
    
    row = sam+'\t'+'\t'.join(ele)+'\n'
    if row not in rows:
        rows.append(row)

fout = open('samplesheet.csv', 'w')
for row in rows:
    fout.write(row)

fout.close()

## Modify the user provided meta data file as per the newly generated fastq files
fin2 = open(args.meta, 'r')
fout2 = open('results/meta_data/meta_data.txt', 'w')
HEADERS = next(csv.reader(open(args.meta, 'r'), delimiter='\t'))
fout2.write('\t'.join(HEADERS)+'\n')
for row in fin2:
    rw = row.strip().split('\t')
    for sample in rows:
        if sample.split('\t')[0].split('_')[0] == rw[11]:
            line = [rw[0], rw[1], rw[2], rw[3], rw[4], rw[5], rw[6], rw[7], rw[8], rw[9], rw[10],
                    sample.split('\t')[0], rw[12], rw[13], rw[14], rw[15], rw[16], rw[17], rw[18], rw[19], rw[20]]
            rout = '\t'.join(line)+'\n'
            fout2.write(rout)

fout2.close()


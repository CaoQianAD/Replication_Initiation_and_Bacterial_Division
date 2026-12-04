# -*- coding: utf-8 -*-
#注释文件和基因组文件必须对应，因为统计基因表达量的时候是根据注释文件中基因的位置进行统计的，如果注释文件中基因文件不对的话，那么统计出来的表达量也不对!!!!!
#注释文件中第一列的基因名称必须和基因组文件（.fa）的第一列名称保持一致，不然会出错。注释文件必须包含"gene""locus_tag"的信息，因为htseq软件只识别locus_tag
#CP这个脚本中设置了只提取feature是“CDS”的进行表达量统计。
#所有样品都是同一个注释文件可用此脚本。
#md5sum -c md5sum_check.txt   md5sum: WARNING: 2 computed checksums did NOT match soapnuke/clean/MG_M/MG_M_1.fq.gz: FAILED 
# conda install python=3.9.0
# 220928_DulDel_GCF_000005845.2_ASM584v2_genomic.gff删除了GCF_000005845.2_ASM584v2_genomic.gff文件中mrcB/cheA/clpB/infB(2个重复)/yibX/mcrB/dnaX(2个重复)/copA(2个重复)/cobB 共9个基因的12个重复注释的行，该文件9486行
# 220928_DulDel_prfBedited_GCF_000005845.2_ASM584v2_genomic.gff在220928_DulDel_GCF_000005845.2_ASM584v2_genomic.gff的基础上删除了prfB多余的一行CDS，并把余下的CDS一行位置坐标改成与biocyc上一样[3,035,184 <- 3,036,282] ，故该文件为9485行 
#python RNA-seq_pip.py



#HTSeq使用注意事项
#1,HTSeq是对有参考基因组的转录组测序数据进行表达量分析的，其输入文件必须有SAM和GTF文件。
#2,一般情况下HTSeq得到的Counts结果会用于下一步不同样品间的基因表达量差异分析，而不是一个样品内部基因的表达量比较。因此，HTSeq设置了-a参数的默认值10，来忽略掉比对到多个位置的reads信息，其结果有利于后续的差异分析。
#3,输入的GTF文件中不能包含可变剪接信息，否则HTSeq会认为每个可变剪接都是单独的基因，导致能比对到多个可变剪接转录本上的reads的计算结果是ambiguous，从而不能计算到基因的count中。即使设置-i参数的值为transcript_id，其结果一样是不准确的，只是得到transcripts的表达量
###https://www.cnblogs.com/triple-y/p/9338890.html


"""

 @author: Pan M. CHU
 @Email: pan_chu@outlook.com
"""

# Built-in/Generic Imports
import os
import sys
from time import sleep
import subprocess as sbps
# […]

# Libs
import pandas as pd
import numpy as np  # Or any other
from RNA_seq_analyzer import RNASeqAnalyzer
import _thread as thread

# […]

# Own modules
#保存目录
save_dir = r"/mnt/j/17_hns_upshift_RNAseq/hns_as_Ref_Output"
#测序数据目录
sample_dir = r"/mnt/j/17_hns_upshift_RNAseq/F26A040004458_BACnxfwpP_0519"

sample_names = os.listdir(sample_dir)

#except_file = ['AU_A1_output', 'AU_A3_output', 'AU_A10_output', 'AU_A13_output', 'AU_A16_output', 'AU_A24_output']
#except_sample = ['_'.join(name.split('_')[:-1]) for name in except_file]
#sample_names = [sample for sample in sample_names if sample not in except_sample]
#因为上述样品已经跑过了，所以用这三行样品让程序不要再跑一次

sample_pars_list = [dict(name=sample, fasta_file=os.listdir(os.path.join(sample_dir, sample))) for sample in
                    sample_names]
#注释文件
genome_fa = "/mnt/j/17_hns_upshift_RNAseq/hns_titration_as_Ref/hns_titration_1655_genome_Liu_lab_AD260605.fa" 
##基因组文件（第一行的名字）需要和注释文件（中基因组的名字）对应，当我们不关心基因结构（翻转，插入什么的），我们可以直接用标准基因组和其对应的注释文件。而不需要用我们自己实验室自己实际测得的基因组。
##注释文件和基因组文件必须对应，因为统计基因表达量的时候是根据注释文件中基因的位置进行统计的，如果注释文件中基因文件不对的话，那么统计出来的表达量也不对
#gff = "./example_data/annotation_file/NC_000913.3.gff3"
gff = "/mnt/j/17_hns_upshift_RNAseq/hns_titration_as_Ref/hns_titration_Final_All_AD260606.gff"
#gff文件和fasta文件，染色体名称必须相同
#测序数据后缀名称，华大测序数据一般是XXX.1.fq.gz,后缀是.fa.gz
#gff文件每修改一次都要重新比对
seq_data_suffix = '.fq.gz'

def stat_thread(obj: RNASeqAnalyzer, thread_index: int):
    obj.counts_statistic()
    thread_exit[thread_index] = True
    return None


thread_exit = []
thread_init = 0
for sample in sample_pars_list:
    sample_fa = sample['fasta_file']
    sample_name = sample['name']
    sample_replicates = list(set([fafile.strip(fafile.split('_')[-1])[0:-1] for fafile in sample_fa]))
    for replicate in sample_replicates:

        print(f'[{replicate}] -> Processing Now')
        fa1 = os.path.join(sample_dir, sample_name, replicate + '_1' + seq_data_suffix)
        fa2 = os.path.join(sample_dir, sample_name, replicate + '_2' + seq_data_suffix)
        process_pip = RNASeqAnalyzer(replicate, genome_fa, gff_ps=gff, seq_ps1=fa1, seq_ps2=fa2,
                                     bowtie_pars={"-p": 64}, output_dir=save_dir)
        process_pip.seq_data_align()
        thread_exit.append(False)
        thread.start_new_thread(stat_thread, (process_pip, thread_init))
        thread_init += 1
        while sum([True if sg == False else False for sg in thread_exit]) >= 6:
            sleep(10)


while False in thread_exit:
    sleep(5)


for sample in sample_pars_list:
    sample_fa = sample['fasta_file']
    sample_name = sample['name']
    sample_replicates = list(set([fafile.strip(fafile.split('_')[-1])[0:-1] for fafile in sample_fa]))
    for replicate in sample_replicates:
        cmd_cp = f"cp {os.path.join(save_dir, replicate + '_output', replicate + '.expression_statistic.csv')} " + \
                 f"{os.path.join(save_dir, replicate + '.expression_statistic.csv')}"
        sbps.run(cmd_cp, shell=True)

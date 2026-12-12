#!/usr/bin/env python3
"""W5: Fitness Browser VOCABULARY extraction (no fitness, QC or phenotype columns).

Committed after the fact (checkpoint paper-w5-plan change 7): this is the exact code that was run on 2026-12-12
16:58 +03 as an inline python heredoc through `ssh shaheen` on the login node login5 (/usr/bin/python3.11,
read-only sqlite URI), a short read of small tables, writing to
/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/paper_w5/meta/. Row counts printed then: fb_organism 74,
fb_experiment_metadata 10,219, fb_compounds 1,405, fb_media_components 12,366, fb_publication 28, fb_gene_counts 74,
fb_kegg_compound 14,973. Later extractions run as Slurm jobs.
"""
import csv
import sqlite3

W = "/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/paper_w5/meta/"
c = sqlite3.connect("file:/scratch/project/k10018/gspa-v3/gspa-v9.7-paper/paper_w5/raw/fitness_browser_20261212/feba.db?mode=ro", uri=True)


def dump(q, fn):
    cur = c.execute(q)
    cols = [d[0] for d in cur.description]
    with open(W + fn, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        n = 0
        for r in cur:
            w.writerow(r)
            n += 1
    print(fn, n)


dump("select * from Organism", "fb_organism.tsv")
dump("select orgId,expName,expDesc,expGroup,expDescLong,media,mediaStrength,temperature,pH,aerobic,condition_1,units_1,concentration_1,condition_2,units_2,concentration_2,condition_3,units_3,concentration_3,condition_4,units_4,concentration_4,pubId from Experiment", "fb_experiment_metadata.tsv")
dump("select * from Compounds", "fb_compounds.tsv")
dump("select * from MediaComponents", "fb_media_components.tsv")
dump("select * from Publication", "fb_publication.tsv")
dump("select orgId,count(*) n_genes, sum(type=1) n_protein from Gene group by orgId", "fb_gene_counts.tsv")
dump("select * from KEGGCompound", "fb_kegg_compound.tsv")

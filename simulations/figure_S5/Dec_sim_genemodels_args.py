#!/usr/bin/env python
"""
Simulate an eQTL study + derive cis-SNP gene models (LASSO weights, GCTA h2) for one tissue/sim,
with every setting taken from the command line.

Same simulation as Dec_sim_genemodels.py: same inputs, same seed per gene (np.random.seed(sim*gene)),
same output files and formats. The defaults are the settings of the main simulations.
Used for Figure S5.

Examples
  # paper settings, all 1000 genes, nqtl 200/500/900 -> log10_sum_log_then_agg/10_20/
  python Dec_sim_genemodels_args.py 1 1 10 20

  # OneK1K-style pseudobulk for Figure S5: mean, then log2 -> log2_mean_agg_then_log/10_20/
  python Dec_sim_genemodels_args.py 1 1 10 20 --genes 1-100 --pb_mode mean --pb_order agg_then_log --log log2
"""
import argparse
import hashlib
import json
import os
import sys
from pathlib import Path
from time import perf_counter

import numpy as np
import pandas as pd
from pandas_plink import read_plink

SCRIPT = Path(__file__).resolve()
SIM_DIR = SCRIPT.parent.parent  # simulations/
FUNCS = SIM_DIR / 'step6_gene_models' / 'genemodel_sims_funcs.py'
sys.path.insert(0, str(FUNCS.parent))
from genemodel_sims_funcs import *  # sim_eqtl_pb, sim_trait_pb, ...

os.chdir(SIM_DIR)  # all paths are relative to simulations/

LOG_FUNCS = {'log10': np.log10, 'log2': np.log2, 'ln': np.log}
PAPER_DROPOUT = 0.8


def parse_genes(s):
    """'1-1000' -> [1..1000]; '1,5,9' -> [1,5,9]; '1-10,20-25' also works."""
    genes = []
    for part in s.split(','):
        if '-' in part:
            a, b = part.split('-')
            genes.extend(range(int(a), int(b) + 1))
        else:
            genes.append(int(part))
    if not genes or min(genes) < 1:
        raise argparse.ArgumentTypeError('genes must be positive integers, e.g. 1-1000 or 1,5,9')
    return sorted(set(genes))


def md5(path):
    h = hashlib.md5()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def get_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    # positional: same order as the original script, so old commands still work
    p.add_argument('sim', type=int)
    p.add_argument('ti', type=int, help='tissue / cell type number')
    p.add_argument('cta', type=int, help='cells per person in the causal cell type (tissue --causal_ti)')
    p.add_argument('ctb', type=int, help='cells per person in every other cell type')

    g = p.add_argument_group('simulation')
    g.add_argument('--genes', type=parse_genes, default=parse_genes('1-1000'), help='genes to run, e.g. 1-1000, 1-10, 1,5,9 (default 1-1000)')
    g.add_argument('--nqtl', type=int, nargs='+', default=[200, 500, 900], help='eQTL sample sizes (default 200 500 900)')
    g.add_argument('--causal_ti', type=int, default=1, help='tissue that gets --cta cells per person (default 1)')
    g.add_argument('--nvar', type=int, default=5, help='eQTL rows per gene in the effect-size file (default 5)')

    g = p.add_argument_group('pseudobulk')
    g.add_argument('--pb_mode', choices=['sum', 'mean'], default='sum',
                   help='sum (main simulations) or mean over all of a donor\'s cells; dropped cells count as 0')
    g.add_argument('--pb_order', choices=['log_then_agg', 'agg_then_log'], default='log_then_agg',
                   help='log each cell then aggregate (main simulations), or aggregate then log')
    g.add_argument('--log', choices=sorted(LOG_FUNCS), default='log10', help='log base (default log10)')
    g.add_argument('--dropout', type=float, default=PAPER_DROPOUT, help='probability each cell is dropped (default 0.8)')

    g = p.add_argument_group('inputs')
    g.add_argument('--eqtl_dir', default='eQTLs_1000sims_Dec')
    g.add_argument('--cish2_file', default='Dec_cish2_pergene_toachievebettercoreg.txt')
    g.add_argument('--eqtl_cohort', default='Simulated_eQTL_Cohort_for_ImputedExpression.txt.gz')
    g.add_argument('--plink_prefix', default='for_cts/1KG_phase3_hapmap3_chr1_50k_SNPs')
    g.add_argument('--n_pred', type=int, default=500, help='people in the eQTL cohort used for predicted expression (default 500)')

    g = p.add_argument_group('output')
    g.add_argument('--out_root', default='',
                   help='output goes to [<out_root>/]<log>_<pb_mode>_<pb_order>[_do<dropout>]/<cta>_<ctb>/ '
                        '(default: setting folder in simulations/, e.g. log10_sum_log_then_agg/10_20/)')
    g.add_argument('--out_dir', default=None, help='exact output folder; overrides --out_root naming')
    g.add_argument('--overwrite', action='store_true', help="replace this tissue/sim's existing output instead of stopping")
    a = p.parse_args()

    if not 0 <= a.dropout < 1:
        p.error('--dropout must be in [0, 1)')
    if a.out_dir is None:
        setting = f'{a.log}_{a.pb_mode}_{a.pb_order}'
        if a.dropout != PAPER_DROPOUT:
            setting += f'_do{a.dropout:g}'
        a.out_dir = os.path.join(a.out_root, setting, f'{a.cta}_{a.ctb}')
    return a


def main():
    a = get_args()
    sim, ti = a.sim, a.ti
    log_func = LOG_FUNCS[a.log]
    num_cells_per_person = a.cta if ti == a.causal_ti else a.ctb
    out = Path(a.out_dir)
    print(f'sim {sim}, tissue {ti} ({"causal" if ti == a.causal_ti else "tagging"} cell type, {num_cells_per_person} cells/person)')
    print(f'pb: {a.log}, {a.pb_mode}, {a.pb_order}, dropout {a.dropout} | genes {a.genes[0]}-{a.genes[-1]} ({len(a.genes)}) | nqtl {a.nqtl}')
    print(f'output: {out}/')

    # output files for this tissue/sim
    f_h2 = out / 'weights/Dec_0.75_ggcoreg' / f'h2_r2_Dec_Group1_Tissue{ti}_sim{sim}.txt.gz'
    f_coef = out / 'weights/Dec_0.75_ggcoreg_coef' / f'coef_Dec_Group1_Tissue{ti}_sim{sim}.txt.gz'
    f_tot = {n: out / f'totalexpression/Dec_0.75_ggcoreg/{n}' / f'TotExp_Dec_Group1_Tissue{ti}_sim{sim}.txt.gz' for n in a.nqtl}
    f_pred = {n: out / f'predExp/Dec_0.75_ggcoreg/{n}' / f'predExp_Dec_Group1_sim{sim}_Tissue{ti}.txt.gz' for n in a.nqtl}
    all_files = [f_h2, f_coef] + list(f_tot.values()) + list(f_pred.values())
    existing = [f for f in all_files if f.exists()]
    if existing and not a.overwrite:
        sys.exit(f'Output already exists (e.g. {existing[0]}). Use --overwrite to replace it, or pick another --out_dir.')
    for f in existing:  # appends below must never land on an old file
        f.unlink()
    for f in all_files:
        f.parent.mkdir(parents=True, exist_ok=True)

    def write(df, f, decimals=None):
        """First write of a file in this run creates it; later writes append."""
        if decimals is not None:
            df = df.round(decimals)
        df.to_csv(f, sep='\t', index=False, header=False, mode='a' if f.exists() else 'w')

    # record exactly what was run (inputs by checksum, so a wrong h2 file is visible)
    settings = {k: v for k, v in vars(a).items()}
    settings['genes'] = f'{a.genes[0]}-{a.genes[-1]} ({len(a.genes)} genes)'
    settings['num_cells_per_person'] = num_cells_per_person
    settings['md5'] = {os.path.basename(x): md5(x) for x in [a.cish2_file, a.eqtl_cohort, a.plink_prefix + '.bed',
                                                               str(FUNCS), str(SCRIPT)]}
    settings['numpy'] = np.__version__
    settings['seed'] = 'np.random.seed(sim*gene), reset at the start of each gene'
    with open(out / f'settings_Tissue{ti}_sim{sim}.json', 'w') as fh:
        json.dump(settings, fh, indent=2)

    time_start = perf_counter()

    # inputs
    b_qtls = np.array(pd.read_csv(os.path.join(a.eqtl_dir, f'Dec_sims_eQTLeffectsizes_0.75rg_SNPpolygen5_tissue{ti}_sim{sim}.txt.gz'),
                                  sep='\t', header=None))
    gene_cish2 = np.array(pd.read_csv(a.cish2_file, sep='\t', header=None))
    z_eqtl = np.array(pd.read_csv(a.eqtl_cohort, sep='\t', header=None))  # 1500 subjects x 50000 SNPs
    read_plink(a.plink_prefix, verbose=False)  # original script loads it; kept as an input check
    if max(a.nqtl) > z_eqtl.shape[0]:
        sys.exit(f'--nqtl {max(a.nqtl)} is larger than the eQTL cohort ({z_eqtl.shape[0]} people)')
    if max(a.genes) > gene_cish2.shape[0]:
        sys.exit(f'gene {max(a.genes)} is past the end of {a.cish2_file} ({gene_cish2.shape[0]} genes)')

    genenum = np.repeat(np.arange(1, max(a.genes) + 1), a.nvar)  # gene number of each row of b_qtls

    for gene in a.genes:
        np.random.seed(int(sim * gene))  # same seed scheme as the paper runs
        x = np.where(genenum == gene)[0]
        min_snp = int(b_qtls[np.min(x), 2])
        max_snp = int(b_qtls[np.max(x), 3])
        sequence = np.arange(min_snp, max_snp + 1)
        b_qtls_pass = np.zeros([max_snp - min_snp + 1, 1])
        x_var = np.concatenate([np.where(sequence == j)[0] for j in b_qtls[x, 0].astype(int)]).astype(int)
        b_qtls_pass[x_var, 0] = b_qtls[x, 1]
        h2 = float(gene_cish2[gene - 1, 0])

        for nqtl in a.nqtl:
            Z_qtl = z_eqtl[range(nqtl), (min_snp - 1):max_snp]
            if np.sum(b_qtls_pass) != 0:
                coef, h2g, hsq_p, r2all, r2train, gexpr = sim_eqtl_pb(
                    gene, ti, sim, Z_qtl, nqtl, b_qtls_pass, h2, num_cells_per_person,
                    log_func=log_func, pb_mode=a.pb_mode, dropout=a.dropout, pb_order=a.pb_order)
            else:  # no eQTLs: expression is random normal, skip LASSO/GCTA
                h2g, hsq_p, r2all, r2train = 0, 1, 0, 0
                gexpr = sim_trait_pb(np.dot(Z_qtl, b_qtls_pass), 0, num_cells_per_person,
                                     log_func=log_func, pb_mode=a.pb_mode, dropout=a.dropout, pb_order=a.pb_order)[0]
            print(f'gene {gene}, nqtl {nqtl}: h2g {h2g}, p {hsq_p}, r2cv {r2all}')

            # built the same way as the original script so the text matches (e.g. 200.0 vs 200)
            write(np.transpose(pd.DataFrame([nqtl, gene, h2g, hsq_p, r2all, r2train])), f_h2)  # r2all is the R2.CV TCSC uses
            write(pd.DataFrame(np.asarray(gexpr).reshape(1, nqtl)), f_tot[nqtl], 4)
            if h2g > 0 and hsq_p < 0.01:
                write(pd.DataFrame(np.append(nqtl, coef)).T, f_coef, 6)
                predexp = np.dot(z_eqtl[range(a.n_pred), (min_snp - 1):max_snp], coef)
                write(pd.DataFrame(predexp).T, f_pred[nqtl], 6)

    print('Elapsed time during the whole program in seconds:', perf_counter() - time_start)


if __name__ == '__main__':
    main()

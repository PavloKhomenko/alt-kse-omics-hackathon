"""Offline threshold sensitivity and exact allele comparisons for ALT."""
import pandas as pd

import two_cohort_rules as rules
from cohort_nulls import simulate

ID = ['group', 'sample', *rules.KEY]


def compare(out, primary):
    # Retain every outlier plus any target calls missed by the secondary screen.
    cols = [*ID, 'gene', 'label']
    both = out[cols + ['confidence', 'reasons']].merge(
        primary[cols], on=ID, how='outer', validate='one_to_one', suffixes=('_screen', '_primary'))
    both = both[both.label_screen.notna() |
                both.label_primary.isin(['somatic_candidate', 'likely_germline'])].copy()
    both['gene'] = both.gene_screen.fillna(both.gene_primary)
    both['label_screen'] = both.label_screen.fillna('not_flagged')
    both['label_primary'] = both.label_primary.fillna('not_assessed')
    return both.drop(columns=['gene_screen', 'gene_primary']).sort_values(ID)


def main():
    counts, filt, qc, sb, aln, cat, studies, pop = rules.load()
    g = rules.screen_grid(counts, filt, qc)
    lax = (g.z >= rules.LAX_Z) & (g.excess >= rules.LAX_EXCESS)
    noise = rules.noise_profile(g, lax, sb)
    ctab = rules.catalog_table(cat, studies)
    primary = pd.read_csv(rules.RES / 'hp_variant_classification.tsv', sep='\t', low_memory=False)
    results = []
    for points in range(4, 9):
        out = rules.outliers(g, lax, sb, noise, aln, ctab, pop, qc, excess_min=points / 100)
        audit = compare(out, primary)
        if points == round(100 * rules.EXCESS_MIN):
            audit.to_csv(rules.RES / 'cohort_agreement.tsv', sep='\t', index=False)
        hits = audit[audit.label_screen == 'somatic_candidate']
        results.append(dict(excess_pp=points, outliers=len(out), candidates=len(hits),
                            high_confidence=(hits.confidence == 'high').sum(),
                            also_primary=(hits.label_primary == 'somatic_candidate').sum(),
                            samples=hits['sample'].nunique(),
                            alleles='|'.join(f'{r.sample}:{r.chrom}:{r.start}:{r.length}'
                                             for r in hits.itertuples())))
    sensitivity = pd.DataFrame(results)
    sensitivity.to_csv(rules.RES / 'cohort_sensitivity.tsv', sep='\t', index=False)
    nulls = simulate()
    nulls.to_csv(rules.RES / 'cohort_nulls.tsv', sep='\t', index=False, float_format='%.9g')
    print(sensitivity.drop(columns='alleles').to_string(index=False))
    print(nulls.groupby('model')[['tests', 'false_flags']].sum())


if __name__ == '__main__':
    main()

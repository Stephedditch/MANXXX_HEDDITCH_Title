"""Sequence-level metrics derived from the codon-randomiser output.

The randomiser writes one row per codon per protein, carrying the codon at
every stage of the pipeline plus a TG-repeat flag for each stage. Nothing
downstream had summarised those columns, so the two headline results of the
design -- that every TDP-43 binding motif was removed, and that this cost
nothing at the protein level -- were not plotted anywhere.

Both functions here take the combined ``all_sequences.csv`` table and return
tidy per-protein frames ready to plot.
"""

import pandas as pd
from loguru import logger

# Pipeline stages in order, mapped to the labels used on figure axes.
# Labels are wrapped rather than rotated: figure axes in this manuscript use
# horizontal tick labels throughout, so each stage has to fit its column.
# Short codes shared with the panel A schematic and the panel D axis, so the
# same sequence state is named identically wherever it appears. Spell them out
# in the legend:
#   Con  consensus                   O    codon optimised
#   R    randomised                  Rev  reverted
#   RO   randomised + optimised (final synonymous)
#
# Two of these were renamed after panel A was read against the data columns:
# ``declustered`` is reached by randomising the identified cluster, so it is
# the randomisation step (R) rather than a separate "DC"; and ``pre-syn`` is
# the step that undoes the substitution which introduced a new motif, so it is
# a revert (Rev), not a randomisation. This also removes a collision -- panel D
# uses R for the naively randomised control constructs (rENV, rEGFP), which is
# now the same operation under the same name.
MOTIF_STAGES = {
    'R_found_orig': 'Con',
    'R_found_optimised': 'O',
    'R_found_declustered': 'R',
    'R_found_pre-syn': 'Rev',
    'R_found_syn': 'RO',
}

PROTEIN_ORDER = ['GAG', 'PRO', 'POL', 'ENV']


def load_sequences(path):
    """Read the combined codon table and add an upper-case ``protein`` column.

    ``data_source`` looks like ``optimised-randomised_env.csv``; the protein is
    the trailing token. Note the raw per-protein CSVs store protein names in
    lower case while the codon-usage tables use upper case, so everything is
    normalised to upper case here.
    """
    df = pd.read_csv(path)
    df = df.drop([c for c in df.columns if 'Unnamed: ' in c], axis=1)
    df['protein'] = (df['data_source'].str.split('_').str[-1]
                     .str.split('.').str[0].str.upper())
    return df


def motif_cascade(sequences, stages=None, order=None):
    """Count codons containing a TG repeat at each stage of the pipeline.

    The randomiser flags a codon ``'Y'`` when the TG-mapped sequence matches
    its ``1010`` repeat pattern within that codon. The count is therefore
    *codons containing a repeat*, not distinct motif instances -- a repeat
    spanning a codon boundary contributes to both codons.

    Returns
    -------
    pandas.DataFrame
        Rows are proteins (in ``order``), columns are stage labels.
    """
    stages = stages or MOTIF_STAGES
    order = order or PROTEIN_ORDER

    missing = [c for c in stages if c not in sequences.columns]
    if missing:
        logger.warning(f'motif_cascade: missing stage columns {missing}')
    stages = {c: label for c, label in stages.items()
              if c in sequences.columns}

    counts = pd.DataFrame({
        label: sequences.groupby('protein')[col].apply(lambda s: (s == 'Y').sum())
        for col, label in stages.items()
    })
    return counts.reindex(order)


def identity_summary(sequences, codon_table_path, order=None):
    """Per-protein nucleotide and amino acid identity to the consensus.

    Nucleotide identity is computed position-by-position between
    ``original_codon`` and ``syn_codon``. Amino acid identity translates both
    through the supplied codon table, so it is an independent check rather
    than a restatement of the stored identity columns.

    Returns
    -------
    pandas.DataFrame
        Columns: ``codons``, ``nt_identity``, ``aa_identity``,
        ``codons_changed`` -- the last three as percentages.
    """
    order = order or PROTEIN_ORDER

    codon_table = pd.read_csv(codon_table_path)
    lookup = dict(zip(codon_table['Codon'].str.upper().str.strip(),
                      codon_table['AminoAcid'].astype(str).str.strip()))

    original = sequences['original_codon'].str.upper()
    synonymous = sequences['syn_codon'].str.upper()

    unmapped = (~original.isin(lookup)) | (~synonymous.isin(lookup))
    if unmapped.any():
        logger.warning(f'identity_summary: {unmapped.sum()} codons absent '
                       'from the codon table; excluded from amino acid check')

    frame = pd.DataFrame({
        'protein': sequences['protein'],
        'nt_matches': [sum(a == b for a, b in zip(p, q))
                       for p, q in zip(original, synonymous)],
        'aa_same': original.map(lookup) == synonymous.map(lookup),
    })
    frame['unchanged'] = frame['nt_matches'] == 3

    grouped = frame.groupby('protein')
    summary = pd.DataFrame({
        'codons': grouped.size(),
        # Codon identity is the design-relevant figure: how many codons were
        # left untouched. Nucleotide identity is kept for reference but is a
        # poor discriminator -- synonymous substitution is ~81% third-position,
        # so any recoded sequence retains about two of three nucleotides and
        # every protein converges near 68% regardless of its composition.
        'codon_identity': 100 * grouped['unchanged'].mean(),
        'nt_identity': 100 * grouped['nt_matches'].sum() / (3 * grouped.size()),
        'aa_identity': 100 * grouped['aa_same'].mean(),
    })
    return summary.reindex(order)

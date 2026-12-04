\donttest{
# ===================================
# Significance tests
# ===================================

## Requires the working example setup in ?load_expts

## Global option
scale_log2r <- TRUE

## Peptides (`Term`, `Term_2`, and `Term_3` are column keys in expt_smry.xlsx)
pepSig(
  W2_bat = ~ Term[
    "W2.BI.TMT2-W2.BI.TMT1",
    "W2.JHU.TMT2-W2.JHU.TMT1",
    "W2.PNNL.TMT2-W2.PNNL.TMT1"
  ],
  W2_loc = ~ Term_2[
    "W2.BI-W2.JHU",
    "W2.BI-W2.PNNL",
    "W2.JHU-W2.PNNL"
  ],
  W16_vs_W2 = ~ Term_3["W16-W2"]
)

pepVol()

## Proteins (formulas match `pepSig` by default)
prnSig()
prnVol()

# Note potential differences between peptide and protein fold changes
# when peptides have missing values in one condition while proteins are observed:
#
#  sequence  |   ref    | sample_1 | sample_2 |  log2FC
# ----------------------------------------------------------
# prnX_pep1  |    0     |   1.15   |    NA    |    NA
# prnX_pep2  |    0     |    NA    |   0.05   |    NA
#
#  protein   |   ref    | sample_1 | sample_2 |  log2FC
# ----------------------------------------------------------
#   prnX     |    0     |   1.15   |   0.05   |   1.10

## Averaged batch effect
# Run both `pepSig` and `prnSig` together for consistency
pepSig(
  W2_loc_2 = ~ Term["(W2.BI.TMT2+W2.BI.TMT1)/2 - (W2.JHU.TMT2+W2.JHU.TMT1)/2"]
)

prnSig()

pepVol()
prnVol()

## Random effects
# Missing-value imputation is recommended before models with random effects
pepImp(m = 2L, maxit = 2L)
prnImp(m = 5L, maxit = 5L)

pepSig(
  impute_na = TRUE,
  W2_vs_W16_fix = ~ Term_3["W16-W2"],
  W2_vs_W16_mix = ~ Term_3["W16-W2"] + (1 | TMT_Set)
)

prnSig(impute_na = TRUE)

pepVol()
prnVol()
}


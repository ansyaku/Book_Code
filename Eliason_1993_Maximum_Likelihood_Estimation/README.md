# Eliason (1993) — Maximum Likelihood Estimation: Logic and Practice

Kode pendamping untuk buku:

> Eliason, S. R. (1993). *Maximum Likelihood Estimation: Logic and Practice*.
> Quantitative Applications in the Social Sciences, No. 96. Newbury Park, CA: SAGE Publications.
> https://doi.org/10.4135/9781412984928

## Isi folder

Terjemahan R dari program GAUSS di Appendix buku. Setiap file berisi fungsi
`*_strts()` (nilai awal), `*_loglik()` (log-likelihood), `*_entropy()`, dan
`*_fit()` (pengganti modul MAXLIK GAUSS, memakai `optim`).

| File | Model | Appendix (hlm.) |
|---|---|---|
| `01_normal_pdf.R` | Normal PDF (mean identitas, varians link log) | 68–71 |
| `02_gamma_pdf.R` | Gamma PDF (mean dan shape link log) | 71–74 |
| `03_multinomial_pf.R` | Multinomial logit PF | 75–77 |
| `04_bivariate_normal_pdf.R` | Bivariate Normal PDF | 78–82 |

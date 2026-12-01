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

## Versi MATLAB (`MATLAB/`)

Isi dan nama fungsinya sama dengan versi R, dengan koreksi yang sama atas
salah ketik di kode GAUSS. Setiap prosedur ada di file fungsinya sendiri:

| Model | Fungsi | Demo + self-test |
|---|---|---|
| Normal PDF | `normal_strts`, `normal_loglik`, `normal_entropy`, `normal_fit` | `demo_01_normal.m` |
| Gamma PDF | `gamma_strts`, `gamma_loglik`, `gamma_entropy`, `gamma_fit` | `demo_02_gamma.m` |
| Multinomial PF | `mnl_strts`, `mnl_loglik`, `mnl_entropy`, `mnl_prob`, `mnl_fit` | `demo_03_multinomial.m` |
| Bivariate Normal PDF | `bvn_strts`, `bvn_loglik`, `bvn_entropy`, `bvn_fit` | `demo_04_bivariate_normal.m` |

Fungsi bantu ada di `MATLAB/private/`. `*_fit` memakai `fminunc` (quasi-Newton,
BFGS), dan galat bakunya dihitung dari Hessian numerik. Matriks desain boleh
berupa matriks atau `table`. Kalau berupa `table`, nama kolomnya dipakai sebagai
label. `[]` berarti konstanta saja. Opsi dikirim sebagai name-value, misalnya
`Start=b0` atau `EstimateRho=false`.

Contoh:

```matlab
cd MATLAB
fit = normal_fit(y, [ones(n,1) z], [ones(n,1) w]);
disp(fit.table); fit.logLik; fit.entropy
```

Kebutuhan: MATLAB R2021a atau lebih baru dan Optimization Toolbox.
Statistics and Machine Learning Toolbox hanya dipakai oleh skrip demo/self-test.
Sudah diuji di R2025a; semua self-test lulus (PASS).

## xtcspqardl 1.0.4

This release corrects the computations below; the 1.0.3 submission (reference metadata only) should be discarded in favour of this one.

* Bug fix: the long-run coefficients were the mean of the panel ratios beta_i / (1 - lambda_i). Following Harding, Lamarche and Pesaran (2020), they are now the plug-in ratio of the mean group estimates, theta(tau) = beta_MG(tau) / (1 - lambda_MG(tau)) (and c_MG / (-rho_MG) for CS-PQARDL), with delta-method standard errors that include the covariance between the coefficients.
* Bug fix: the half-life was the mean of the panel half-lives; it is now ln(0.5) / ln(lambda_MG).
* The mean group covariance of the slopes now includes the off-diagonal terms.
* The QCCEMG short-run and long-run estimates, standard errors and half-life agree with the Stata command xtcspqardl (SSC) on the same data (long run 0.7058, s.e. 0.0600).

## Test environments

* Ubuntu 24.04, R 4.3.3 and R-devel, R CMD check --as-cran

## R CMD check results

0 errors | 0 warnings | 0 notes

# Regenerate the 168 plotted eigenvalue markers of Figure 5c with base R, and compare them with
# the marker positions read from the PDF (axis units, via the axis tick marks).
# Exits non-zero unless every coordinate is within TOL axis units of the generated one.
# Run from this folder:  Rscript replay.R
NAME <- "Microbial-Ecology-2024-PMC11082002-10.1007--s00248-024-02365-4-jacobian-eigenvalue-figure"
TOL  <- 3e-4

lo <- c(-2.5, -1.0, -0.7, -2.3, -2.0, -1.5, -2.5)
hi <- c( 1.5,  2.5,  4.0,  2.0,  1.5,  1.0,  1.5)

set.seed(123)
gen <- list()
for (st in 1:7) {
  real <- runif(12, lo[st], hi[st])
  imag <- rnorm(12, 0, 0.5)
  gen[[st]] <- cbind(real = c(real, real), imag = c(imag, -imag))   # conjugate pairs
}

pts   <- read.csv(paste0(NAME, ".csv"), stringsAsFactors = FALSE)
ticks <- read.csv("axis_ticks.csv", stringsAsFactors = FALSE)
cal <- function(axis, panel) {                   # position = c + s * value
  t <- ticks[ticks$axis == axis & ticks$panel == panel, ]
  coef(lm(position_pt ~ value, data = t))
}
cx <- cal("real", "all")
n_ok <- 0; n_all <- 0; worst <- 0
for (i in seq_len(nrow(pts))) {
  st <- as.integer(substr(pts$panel[i], 3, 3)); k <- pts$point[i]
  cy <- cal("imaginary", pts$panel[i])
  pub <- c((pts$marker_x_pt[i] - cx[1]) / cx[2], (pts$marker_y_pt[i] - cy[1]) / cy[2])
  d <- abs(pub - gen[[st]][k, ])
  n_ok <- n_ok + sum(d <= TOL); n_all <- n_all + 2; worst <- max(worst, d)
}
cat(sprintf("largest |published - generated| = %.2e axis units (tolerance %g)\n", worst, TOL))
cat(sprintf("%d of %d plotted coordinates reproduced within %g axis units (168 markers x real and imaginary part)\n",
            n_ok, n_all, TOL))
if (n_ok != n_all) quit(status = 1)

# Simulation generator.
# Shape functions: the six standard test signals (Donoho-Johnstone style).
# Truth: lambda_i = max(0.01, C f(x_i)/max f),
# x_i = (i-1)/(n-1), b = log lambda (the primary target is exp(b)).

spike.f <- function(t)
  0.75*exp(-500*(t - 0.23)^2) + 1.5*exp(-2000*(t - 0.33)^2) + 3*exp(-8000*(t - 0.47)^2) +
  2.25*exp(-16000*(t - 0.69)^2) + 0.5*exp(-32000*(t - 0.83)^2)

angles.f <- function(t) {
  s <- ((2*t + 0.5)*(t <= 0.15)) + ((-12*(t - 0.15) + 0.8)*(t > 0.15 & t <= 0.2)) +
    0.2*(t > 0.2 & t <= 0.5) + ((6*(t - 0.5) + 0.2)*(t > 0.5 & t <= 0.6)) +
    ((-10*(t - 0.6) + 0.8)*(t > 0.6 & t <= 0.65)) + ((-0.5*(t - 0.65) + 0.3)*(t > 0.65 & t <= 0.85)) +
    ((2*(t - 0.85) + 0.2)*(t > 0.85))
  3/5*((5/(max(s) - min(s)))*s - 1.6) - 0.0419569
}

cblocks.f <- function(t) {
  pos <- c(0.1, 0.13, 0.15, 0.23, 0.25, 0.4, 0.44, 0.65, 0.76, 0.78, 0.81)
  hgt <- 2.88/5*c(4, -5, 3, -4, 5, -4.2, 2.1, 4.3, -3.1, 2.1, -4.2)
  f <- rep(0, length(t))
  for (i in seq_along(pos)) f <- f + (1 + sign(t - pos[i]))*(hgt[i]/2)
  f[f < 0] <- 0
  f
}

sblocks.f <- function(t) {
  n <- length(t); stopifnot(n %% 8 == 0)
  c(rep(0, n/8), rep(0.5, n/4), rep(0, n/8), rep(1.5, n/8), rep(0, n/8), rep(3, n/8), rep(0, n/8))
}

heavi.f <- function(t) {
  h <- 4*sin(4*pi*t) - sign(t - 0.3) - sign(0.72 - t)
  f <- h/sqrt(var(h))*2.99/3.366185
  f - min(f)
}

bursts.f <- function(t) {
  I1 <- exp(-(abs(t - 0.2)/0.01)^1.2)*(t <= 0.2) + exp(-(abs(t - 0.2)/0.03)^1.2)*(t > 0.2)
  I2 <- exp(-(abs(t - 0.3)/0.01)^1.2)*(t <= 0.3) + exp(-(abs(t - 0.3)/0.03)^1.2)*(t > 0.3)
  I3 <- exp(-(abs(t - 0.4)/0.01)^1.2)*(t <= 0.4) + exp(-(abs(t - 0.4)/0.03)^1.2)*(t > 0.4)
  2.99/4.51804*(4*I1 + 3*I2 + 4.5*I3)
}

shape_f <- list(sblocks = sblocks.f, cblocks = cblocks.f, heavi = heavi.f,
                angles = angles.f, bursts = bursts.f, spike = spike.f)

true_log_signal <- function(shape, n, C, min_lambda = 0.01) {
  f <- shape_f[[shape]](seq(0, 1, length.out = n))
  log(pmax(min_lambda, C*f/max(f)))
}

# NB generator: centred log-gamma residual with variance v.
nb_theta <- function(v) exp(uniroot(function(l) trigamma(exp(l)) - v, c(-20, 20), tol = 1e-12)$root)

# One dataset from a grid row (generator, shape, n, C, noise, seed).
make_dataset <- function(cell) {
  set.seed(cell$seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  b <- true_log_signal(cell$shape, cell$n, cell$C)
  if (cell$generator == "PLN") {
    eps <- sqrt(cell$noise)*rnorm(cell$n)
    theta <- NA_real_
  } else {
    theta <- nb_theta(cell$noise)
    eps <- log(rgamma(cell$n, shape = theta, rate = theta)) - (digamma(theta) - log(theta))
  }
  y <- rpois(cell$n, exp(b + eps))
  list(y = y, b = b, truth = exp(b), eps = eps, theta = theta, exposure = 1)
}

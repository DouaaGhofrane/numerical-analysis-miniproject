# ============================================================================
# CHAPITRE 4: INTERPOLATION POLYNOMIALE
# ============================================================================
cat("\n\n### CHAPITRE 4: INTERPOLATION POLYNOMIALE ###\n")

# Données expérimentales: déplacement de 4 masses (exemple physique)
t_data <- c(0, 0.5, 1.0, 1.5, 2.0)
x_data <- c(0, 1.2, 1.8, 1.5, 0.8)

cat("\nDonnées expérimentales:\n")
print(data.frame(Temps=t_data, Position=x_data))

# --- Méthode 4.1: Interpolation directe (Naive) ---
interpolation_directe <- function(x, y) {
  n <- length(x)
  A <- matrix(0, n, n)
  for (i in 1:n) {
    A[i,] <- x[i]^(0:(n-1))
  }
  coefs <- solve(A, y)
  return(coefs)
}

coefs_direct <- interpolation_directe(t_data, x_data)
cat("\nCoefficients du polynôme (méthode directe):\n")
print(coefs_direct)

poly_eval <- function(coefs, x) {
  n <- length(coefs)
  return(sum(coefs * x^(0:(n-1))))
}

# --- Méthode 4.2: Lagrange ---
lagrange <- function(x, y, x_eval) {
  n <- length(x)
  result <- 0
  for (i in 1:n) {
    L <- 1
    for (j in 1:n) if (i != j) L <- L * (x_eval - x[j]) / (x[i] - x[j])
    result <- result + y[i] * L
  }
  return(result)
}

# --- Méthode 4.3: Différences divisées (Newton) ---
differences_divisees <- function(x, y) {
  n <- length(x)
  DD <- matrix(0, n, n)
  DD[,1] <- y
  for (j in 2:n) for (i in j:n) DD[i,j] <- (DD[i,j-1]-DD[i-1,j-1])/(x[i]-x[i-j+1])
  return(DD)
}

newton_poly <- function(x, y, DD, x_eval) {
  n <- length(x)
  result <- y[1]
  prod <- 1
  for (i in 2:n) {
    prod <- prod * (x_eval - x[i-1])
    result <- result + DD[i,i]*prod
  }
  return(result)
}

DD <- differences_divisees(t_data, x_data)

# --- Méthode 4.4: Différences finies (Newton équidistant) ---
differences_finies <- function(y) {
  n <- length(y)
  DF <- matrix(0,n,n)
  DF[,1] <- y
  for (j in 2:n) for (i in 1:(n-j+1)) DF[i,j] <- DF[i+1,j-1]-DF[i,j-1]
  return(DF)
}

DF <- differences_finies(x_data)

# --- Visualisation ---
t_eval <- seq(min(t_data), max(t_data), length.out=200)
y_direct <- sapply(t_eval, function(t) poly_eval(coefs_direct, t))
y_lagrange <- sapply(t_eval, function(t) lagrange(t_data, x_data, t))
y_newton <- sapply(t_eval, function(t) newton_poly(t_data, x_data, DD, t))

# Pour différences finies (Newton équidistant)
h <- t_data[2]-t_data[1]  # pas équidistant
newton_forward <- function(DF, x_data, x_eval, h) {
  n <- length(x_data)
  t <- (x_eval - x_data[1])/h
  result <- DF[1,1]
  prod <- 1
  for (i in 1:(n-1)) {
    prod <- prod * (t - (i-1))
    result <- result + prod*DF[1,i+1]/factorial(i)
  }
  return(result)
}
y_diff_finies <- sapply(t_eval, function(t) newton_forward(DF, t_data, t, h))

# --- Tracé comparatif ---
plot(t_data, x_data, pch=19, col="black", xlab="Temps (s)", ylab="Déplacement (m)", main="Interpolation polynomiale")
lines(t_eval, y_direct, col="blue", lwd=2)
lines(t_eval, y_lagrange, col="red", lwd=2, lty=2)
lines(t_eval, y_newton, col="green", lwd=2, lty=3)
lines(t_eval, y_diff_finies, col="purple", lwd=2, lty=4)

legend("topright", legend=c("Données expérimentales","Directe","Lagrange","Newton","Différences finies"),
       col=c("black","blue","red","green","purple"), pch=c(19,NA,NA,NA,NA), lwd=c(NA,2,2,2,2), lty=c(NA,1,2,3,4))

cat("\nGraphique généré: comparaison des méthodes d'interpolation\n")

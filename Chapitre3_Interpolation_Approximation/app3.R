# ============================================================================
# CHAPITRE 3: RÉSOLUTION D'ÉQUATIONS NON LINÉAIRES
# ============================================================================
cat("\n\n### CHAPITRE 3: ÉQUATIONS NON LINÉAIRES ###\n")

# --------------------
# Contexte physique
# --------------------
cat("\nContexte physique:\n")
cat("Système de 4 masses reliées par des ressorts et soumises à des forces externes.\n")
cat("Les paramètres du système sont :\n")
cat("Masses : m1 = m2 = m3 = m4 = 1 kg\n")
cat("Constantes de rigidité : k1 = 5 N/m, k2 = 6 N/m, k3 = 6 N/m, k4 = 4 N/m\n")
cat("Coefficient d'amortissement : c = 0.5 Ns/m\n")
cat("Forces appliquées : F = [10, 5, 5, 10]^T N\n")

# --------------------
# Equation physique étudiée
# --------------------
# On cherche la fréquence de résonance ω du système
# Équation non-linéaire (exemple simplifié pour le 1er mode)
# tan(ω) - ω = 0, pour ω ∈ [4,5]

f <- function(x) tan(x) - x
df <- function(x) 1/cos(x)^2 - 1

# --------------------
# Méthode 1: Dichotomie
# --------------------
dichotomie <- function(f, a, b, tol=1e-6) {
  if (f(a) * f(b) > 0) stop("f(a) et f(b) doivent être de signes opposés")
  iter <- 0
  history <- c()
  while ((b - a) > tol) {
    c <- (a + b)/2
    history <- c(history, c)
    if (f(c) == 0) return(list(root=c, iterations=iter, history=history))
    if (f(a) * f(c) < 0) {
      b <- c
    } else {
      a <- c
    }
    iter <- iter + 1
  }
  return(list(root=(a+b)/2, iterations=iter, history=history))
}

sol_dicho <- dichotomie(f, 4, 5)
cat(sprintf("\nDichotomie : racine = %.8f après %d itérations\n",
            sol_dicho$root, sol_dicho$iterations))

# --------------------
# Méthode 2: Newton-Raphson (Méthode de la tangente)
# --------------------
newton <- function(f, df, x0, tol=1e-6, max_iter=50) {
  x <- x0
  history <- c(x)
  for (k in 1:max_iter) {
    x_new <- x - f(x)/df(x)
    history <- c(history, x_new)
    if (abs(x_new - x) < tol) {
      return(list(root=x_new, iterations=k, history=history))
    }
    x <- x_new
  }
  warning("Newton : nombre maximal d'itérations atteint")
  return(list(root=x, iterations=max_iter, history=history))
}

sol_newton <- newton(f, df, 4.5)
cat(sprintf("Newton-Raphson : racine = %.8f après %d itérations\n",
            sol_newton$root, sol_newton$iterations))

# --------------------
# Méthode 3: Point fixe
# --------------------
# Réécriture x = g(x) = atan(x) + x/2
g <- function(x) atan(x) + x/2
point_fixe <- function(g, x0, tol=1e-6, max_iter=100) {
  x <- x0
  history <- c(x)
  for (k in 1:max_iter) {
    x_new <- g(x)
    history <- c(history, x_new)
    if (abs(x_new - x) < tol) {
      return(list(root=x_new, iterations=k, history=history))
    }
    x <- x_new
  }
  warning("Point fixe : nombre maximal d'itérations atteint")
  return(list(root=x, iterations=max_iter, history=history))
}

sol_pf <- point_fixe(g, 4.5)
cat(sprintf("Point fixe : racine = %.8f après %d itérations\n",
            sol_pf$root, sol_pf$iterations))

# ============================================================================
# VISUALISATION DE LA CONVERGENCE
# ============================================================================
par(mfrow=c(2,2), mar=c(4,4,2,2), oma=c(0,0,2,0))

# 1. Historique des itérations - Dichotomie
plot(sol_dicho$history, type="o", col="blue", lwd=2, pch=19,
     xlab="Itération", ylab="Valeur de x", main="Dichotomie")
abline(h=sol_dicho$root, col="gray", lty=2)

# 2. Historique des itérations - Newton-Raphson
plot(sol_newton$history, type="o", col="red", lwd=2, pch=19,
     xlab="Itération", ylab="Valeur de x", main="Newton-Raphson")
abline(h=sol_newton$root, col="gray", lty=2)

# 3. Historique des itérations - Point fixe
plot(sol_pf$history, type="o", col="green", lwd=2, pch=19,
     xlab="Itération", ylab="Valeur de x", main="Point fixe")
abline(h=sol_pf$root, col="gray", lty=2)

# 4. Comparaison des méthodes
plot(1:length(sol_dicho$history), sol_dicho$history, type="o", col="blue", pch=19, lwd=2,
     xlab="Itération", ylab="Valeur de x", main="Comparaison des méthodes")
lines(1:length(sol_newton$history), sol_newton$history, type="o", col="red", pch=17, lwd=2)
lines(1:length(sol_pf$history), sol_pf$history, type="o", col="green", pch=15, lwd=2)
abline(h=sol_dicho$root, col="gray", lty=2)
legend("topright", legend=c("Dichotomie","Newton-Raphson","Point fixe"),
       col=c("blue","red","green"), pch=c(19,17,15), lwd=2, bty="n")

par(mfrow=c(1,1))

# ============================================================================
# CHAPITRE 7: ÉQUATIONS DIFFÉRENTIELLES ORDINAIRES (EDO)
# ============================================================================
cat("\n\n### CHAPITRE 7: ÉQUATIONS DIFFÉRENTIELLES ###\n")

# --- Paramètres physiques simplifiés ---
m <- 1       # masse (kg)
c <- 0.5     # coefficient d'amortissement (Ns/m)
k <- 4       # raideur du ressort (N/m)

# --- Écriture du système sous forme y' = f(t, y) ---
# y = (y1, y2) avec y1 = position, y2 = vitesse
f_edo <- function(t, y) {
  y1 <- y[1]
  y2 <- y[2]
  dy1 <- y2
  dy2 <- -(c/m)*y2 - (k/m)*y1
  return(c(dy1, dy2))
}

# --- Conditions initiales et intervalle ---
y0 <- c(1, 0)       # y1(0) = 1, y2(0) = 0
t_span <- c(0, 10)  # intervalle de temps
h <- 0.1            # pas

# --------------------
# Méthode 1: Euler
# --------------------
euler <- function(f, y0, t_span, h) {
  t <- seq(t_span[1], t_span[2], by=h)
  n <- length(t)
  m <- length(y0)
  y <- matrix(0, n, m)
  y[1,] <- y0
  for (i in 1:(n-1)) y[i+1,] <- y[i,] + h*f(t[i], y[i,])
  return(list(t=t, y=y))
}
sol_euler <- euler(f_edo, y0, t_span, h)

# --------------------
# Méthode 2: Taylor d'ordre 2 (approximation simple)
# --------------------
taylor2 <- function(f, y0, t_span, h) {
  t <- seq(t_span[1], t_span[2], by=h)
  n <- length(t)
  m <- length(y0)
  y <- matrix(0, n, m)
  y[1,] <- y0
  for (i in 1:(n-1)) {
    dy1 <- f(t[i], y[i,])
    # dérivée seconde approximée pour Taylor2 (simplifiée)
    d2y <- f(t[i]+h, y[i,] + h*dy1) - dy1
    y[i+1,] <- y[i,] + h*dy1 + h^2/2 * d2y
  }
  return(list(t=t, y=y))
}
sol_taylor2 <- taylor2(f_edo, y0, t_span, h)

# --------------------
# Méthode 3: Runge-Kutta 2 (RK2)
# --------------------
rk2 <- function(f, y0, t_span, h) {
  t <- seq(t_span[1], t_span[2], by=h)
  n <- length(t)
  m <- length(y0)
  y <- matrix(0, n, m)
  y[1,] <- y0
  for (i in 1:(n-1)) {
    k1 <- f(t[i], y[i,])
    k2 <- f(t[i]+h, y[i,]+h*k1)
    y[i+1,] <- y[i,] + h/2*(k1+k2)
  }
  return(list(t=t, y=y))
}
sol_rk2 <- rk2(f_edo, y0, t_span, h)

# --------------------
# Méthode 4: Runge-Kutta 4 (RK4)
# --------------------
rk4 <- function(f, y0, t_span, h) {
  t <- seq(t_span[1], t_span[2], by=h)
  n <- length(t)
  m <- length(y0)
  y <- matrix(0, n, m)
  y[1,] <- y0
  for (i in 1:(n-1)) {
    k1 <- f(t[i], y[i,])
    k2 <- f(t[i]+h/2, y[i,]+h/2*k1)
    k3 <- f(t[i]+h/2, y[i,]+h/2*k2)
    k4 <- f(t[i]+h, y[i,]+h*k3)
    y[i+1,] <- y[i,] + h/6*(k1 + 2*k2 + 2*k3 + k4)
  }
  return(list(t=t, y=y))
}
sol_rk4 <- rk4(f_edo, y0, t_span, h)

# ============================================================================
# VISUALISATION COMPARATIVE
# ============================================================================
cat("\nGénération des graphiques comparatifs des EDO...\n")

par(mfrow=c(1,2))

# 1. Position vs Temps
plot(sol_euler$t, sol_euler$y[,1], type="l", col="red", lwd=2,
     ylim=range(c(sol_euler$y[,1], sol_taylor2$y[,1], sol_rk2$y[,1], sol_rk4$y[,1])),
     xlab="Temps (s)", ylab="Position", main="Comparaison des méthodes")
lines(sol_taylor2$t, sol_taylor2$y[,1], col="orange", lwd=2)
lines(sol_rk2$t, sol_rk2$y[,1], col="green", lwd=2)
lines(sol_rk4$t, sol_rk4$y[,1], col="blue", lwd=2)
legend("topright", legend=c("Euler","Taylor2","RK2","RK4"),
       col=c("red","orange","green","blue"), lty=1, lwd=2)

# 2. Erreur relative (par rapport à RK4)
erreur_euler <- abs(sol_euler$y[,1] - sol_rk4$y[,1])
erreur_taylor2 <- abs(sol_taylor2$y[,1] - sol_rk4$y[,1])
erreur_rk2 <- abs(sol_rk2$y[,1] - sol_rk4$y[,1])
plot(sol_euler$t, erreur_euler, type="l", col="red", lwd=2,
     ylim=c(0,max(c(erreur_euler, erreur_taylor2, erreur_rk2))),
     xlab="Temps (s)", ylab="Erreur", main="Erreur par rapport à RK4")
lines(sol_taylor2$t, erreur_taylor2, col="orange", lwd=2)
lines(sol_rk2$t, erreur_rk2, col="green", lwd=2)
abline(h=0, col="blue", lty=2)
legend("topright", legend=c("Euler","Taylor2","RK2"), col=c("red","orange","green"),
       lty=1, lwd=2)

par(mfrow=c(1,1))

# ============================================================================
# RAPPORT FINAL (Résumé)
# ============================================================================
cat("\n=== RAPPORT FINAL CHAPITRE 7 ===\n")
cat(sprintf("Position finale (Euler)     : %.4f\n", sol_euler$y[nrow(sol_euler$y),1]))
cat(sprintf("Position finale (Taylor2)   : %.4f\n", sol_taylor2$y[nrow(sol_taylor2$y),1]))
cat(sprintf("Position finale (RK2)       : %.4f\n", sol_rk2$y[nrow(sol_rk2$y),1]))
cat(sprintf("Position finale (RK4)       : %.4f\n", sol_rk4$y[nrow(sol_rk4$y),1]))
cat(sprintf("Erreur maximale Euler vs RK4     : %.4e\n", max(erreur_euler)))
cat(sprintf("Erreur maximale Taylor2 vs RK4   : %.4e\n", max(erreur_taylor2)))
cat(sprintf("Erreur maximale RK2 vs RK4       : %.4e\n", max(erreur_rk2)))
cat("\n=== FIN Chapitre 7 ===\n")

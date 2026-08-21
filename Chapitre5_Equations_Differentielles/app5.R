# ============================================================================
# CHAPITRE 5: VALEURS PROPRES ET VECTEURS PROPRES
# ============================================================================
cat("\n\n### CHAPITRE 5: VALEURS PROPRES ET VECTEURS PROPRES ###\n")

# --- Matrice K du système physique ---
cat("\nMatrice de rigidité K:\n")
print(K)

# --- Méthode 5.1: Puissance itérée ---
puissance_iteree <- function(A, tol=1e-6, max_iter=100) {
  n <- nrow(A)
  v <- rep(1, n) / sqrt(n)
  for (k in 1:max_iter) {
    v_new <- A %*% v
    v_new <- v_new / sqrt(sum(v_new^2))
    lambda <- t(v_new) %*% A %*% v_new
    if (max(abs(v_new - v)) < tol) {
      cat(sprintf("Puissance itérée converge en %d itérations\n", k))
      return(list(lambda=as.numeric(lambda), vecteur=v_new))
    }
    v <- v_new
  }
  warning("Puissance itérée: nombre maximal d'itérations atteint")
  return(list(lambda=as.numeric(lambda), vecteur=v))
}

eigen1 <- puissance_iteree(K)
cat(sprintf("\nPlus grande valeur propre: %.6f\n", eigen1$lambda))
cat("Vecteur propre associé:\n")
print(eigen1$vecteur)

# --- Méthode 5.2: Déflation ---
deflation <- function(A, lambda, v) {
  return(A - lambda * v %*% t(v))
}

A_deflated <- deflation(K, eigen1$lambda, eigen1$vecteur)
eigen2 <- puissance_iteree(A_deflated)
cat(sprintf("\nDeuxième valeur propre (déflation): %.6f\n", eigen2$lambda))

# --- Méthode 5.3: Jacobi pour matrices symétriques ---
jacobi_eigenvalues <- function(A, tol=1e-6, max_iter=100) {
  n <- nrow(A)
  V <- diag(n)
  for (iter in 1:max_iter) {
    # Plus grand élément hors diagonale
    max_val <- 0
    p <- 1; q <- 2
    for (i in 1:(n-1)) for (j in (i+1):n) if (abs(A[i,j]) > max_val) { max_val <- abs(A[i,j]); p <- i; q <- j }
    if (max_val < tol) {
      cat(sprintf("Jacobi converge en %d itérations\n", iter))
      return(list(valeurs=diag(A), vecteurs=V))
    }
    theta <- ifelse(A[p,p]==A[q,q], pi/4, 0.5*atan(2*A[p,q]/(A[p,p]-A[q,q])))
    G <- diag(n); G[p,p] <- cos(theta); G[q,q] <- cos(theta); G[p,q] <- -sin(theta); G[q,p] <- sin(theta)
    A <- t(G) %*% A %*% G
    V <- V %*% G
  }
  return(list(valeurs=diag(A), vecteurs=V))
}

eigen_jacobi <- jacobi_eigenvalues(K)
cat("\nValeurs propres (méthode de Jacobi):\n")
print(sort(eigen_jacobi$valeurs, decreasing=TRUE))

# Comparaison avec fonction R
eigen_R <- eigen(K)
cat("\nValeurs propres (fonction R):\n")
print(eigen_R$values)

# ============================================================================
# VISUALISATION DES MODES DE VIBRATION
# ============================================================================
cat("\nGénération du graphique des modes de vibration...\n")

mode_plot <- function(vecteurs, titre="Modes de vibration", couleurs=NULL) {
  n <- nrow(vecteurs)
  m <- ncol(vecteurs)
  if (is.null(couleurs)) couleurs <- rainbow(m)
  plot(1:n, vecteurs[,1], type="b", pch=19, col=couleurs[1], ylim=c(min(vecteurs), max(vecteurs)),
       xlab="Masse", ylab="Amplitude", main=titre)
  for (i in 2:m) {
    lines(1:n, vecteurs[,i], type="b", pch=19, col=couleurs[i])
  }
  legend("topright", legend=paste("Mode", 1:m), col=couleurs, pch=19, lwd=2, bty="n")
}

# Utiliser les vecteurs propres de Jacobi pour la visualisation
mode_plot(eigen_jacobi$vecteurs, titre="Modes de vibration du système (Jacobi)")

cat("\nGraphique généré: chaque courbe représente un mode de vibration.\n")

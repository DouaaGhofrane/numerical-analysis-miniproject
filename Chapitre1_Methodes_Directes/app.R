cat("=== PROJET: SYSTÈME MÉCANIQUE VIBRATOIRE ===\n\n")

# ============================================================================
# CHAPITRE 1: RÉSOLUTION DES SYSTÈMES LINÉAIRES (MÉTHODES DIRECTES)
# ============================================================================
cat("\n### CHAPITRE 1: MÉTHODES DIRECTES ###\n")

# Problème: Calculer les positions d'équilibre de 4 masses reliées
# Système: K*x = F où K est la matrice de rigidité

# Matrice de rigidité du système
K <- matrix(c(
  5, -2, 0, 0,
  -2, 6, -2, 0,
  0, -2, 6, -2,
  0, 0, -2, 4
), nrow=4, byrow=TRUE)

F <- c(10, 5, 5, 10)  # Forces appliquées

cat("\nMatrice de rigidité K:\n")
print(K)
cat("\nVecteur des forces F:\n")
print(F)

# --- Méthode 1.1: Élimination de Gauss (sans pivot) ---
gauss_ordinaire <- function(A, b) {
  n <- nrow(A)
  Ab <- cbind(A, b)
  
  # Élimination progressive (algorithme de Gauss)
  for (k in 1:(n-1)) {
    if (Ab[k,k] == 0) {
      stop("Pivot nul détecté - utiliser pivot partiel")
    }
    for (i in (k+1):n) {
      # Calcul du multiplicateur l_ik = a^(k)_ik / a^(k)_kk
      m <- Ab[i,k] / Ab[k,k]
      # L^(k+1)_i <- L^(k)_i - m * L^(k)_k
      Ab[i,] <- Ab[i,] - m * Ab[k,]
    }
  }
  
  # Résolution par retour arrière (substitution)
  x <- rep(0, n)
  x[n] <- Ab[n, n+1] / Ab[n, n]
  for (i in (n-1):1) {
    x[i] <- (Ab[i, n+1] - sum(Ab[i, (i+1):n] * x[(i+1):n])) / Ab[i, i]
  }
  return(x)
}

sol_gauss <- gauss_ordinaire(K, F)
cat("\nSolution par Gauss ordinaire:\n")
print(sol_gauss)

# --- Méthode 1.2: Gauss avec Pivot Partiel ---
gauss_pivot_partiel <- function(A, b) {
  n <- nrow(A)
  Ab <- cbind(A, b)
  j <- 0  # Compteur de permutations pour det(A)
  
  for (k in 1:(n-1)) {
    # Stratégie du pivot partiel: |a^(k)_ik| = max{|a^(k)_lk|, k≤l≤n}
    max_idx <- which.max(abs(Ab[k:n, k])) + k - 1
    
    if (max_idx != k) {
      # Échange de lignes
      temp <- Ab[k,]
      Ab[k,] <- Ab[max_idx,]
      Ab[max_idx,] <- temp
      j <- j + 1  # Incrémenter le compteur de permutations
    }
    
    if (Ab[k,k] == 0) {
      stop("Matrice singulière")
    }
    
    # Élimination
    for (i in (k+1):n) {
      m <- Ab[i,k] / Ab[k,k]
      Ab[i,] <- Ab[i,] - m * Ab[k,]
    }
  }
  
  # Substitution arrière
  x <- rep(0, n)
  x[n] <- Ab[n, n+1] / Ab[n, n]
  for (i in (n-1):1) {
    x[i] <- (Ab[i, n+1] - sum(Ab[i, (i+1):n] * x[(i+1):n])) / Ab[i, i]
  }
  
  # Calcul du déterminant: det(A) = (-1)^j * prod(a^(k)_kk)
  det_A <- (-1)^j * prod(diag(Ab[,1:n]))
  
  return(list(solution=x, determinant=det_A, permutations=j))
}

res_pivot <- gauss_pivot_partiel(K, F)
cat("\nSolution par Gauss avec pivot partiel:\n")
print(res_pivot$solution)
cat("\nDéterminant de K:", res_pivot$determinant, "\n")
cat("Nombre de permutations:", res_pivot$permutations, "\n")

# --- Méthode 1.3: Décomposition LU (sans pivot) ---
# Condition: det(A^[k]) ≠ 0 (sous-matrices principales inversibles)
decomposition_LU <- function(A) {
  n <- nrow(A)
  L <- diag(n)
  U <- A
  
  # Algorithme L
  for (k in 1:(n-1)) {
    if (U[k,k] == 0) {
      stop("Décomposition LU impossible - pivot nul (utiliser LU avec pivot)")
    }
    
    for (i in (k+1):n) {
      # l_ik = a^(k)_ik / a^(k)_kk
      L[i,k] <- U[i,k] / U[k,k]
      
      # Mise à jour de U
      for (j in k:n) {
        U[i,j] <- U[i,j] - L[i,k] * U[k,j]
      }
    }
  }
  return(list(L=L, U=U))
}

LU <- decomposition_LU(K)
cat("\nDécomposition LU (A = L*U):\n")
cat("Matrice L (triangulaire inférieure):\n")
print(LU$L)
cat("Matrice U (triangulaire supérieure):\n")
print(LU$U)

# Résolution avec LU: AX = b ⟺ L(UX) = b ⟺ {LY = b, UX = Y}
solve_LU <- function(L, U, b) {
  n <- nrow(L)
  
  # 1. Résolution LY = b (substitution progressive)
  y <- rep(0, n)
  for (i in 1:n) {
    if (i == 1) {
      y[i] <- b[i] / L[i,i]
    } else {
      y[i] <- (b[i] - sum(L[i, 1:(i-1)] * y[1:(i-1)])) / L[i,i]
    }
  }
  
  # 2. Résolution UX = Y (substitution arrière)
  x <- rep(0, n)
  for (i in n:1) {
    if (i == n) {
      x[i] <- y[i] / U[i,i]
    } else {
      x[i] <- (y[i] - sum(U[i, (i+1):n] * x[(i+1):n])) / U[i,i]
    }
  }
  return(x)
}

sol_LU <- solve_LU(LU$L, LU$U, F)
cat("\nSolution par décomposition LU:\n")
print(sol_LU)

# Vérification: L*U = K
cat("\nVérification L*U = K:\n")
print(LU$L %*% LU$U)

# --- Méthode 1.4: Décomposition de Cholesky ---
# Condition: A symétrique et définie positive
# A = R*R^T où R est triangulaire inférieure

# Vérification: K est symétrique et définie positive
verifier_cholesky <- function(A) {
  n <- nrow(A)
  
  # Test 1: Symétrie (A = A^T)
  if (!all.equal(A, t(A))) {
    return(list(possible=FALSE, raison="Matrice non symétrique"))
  }
  
  # Test 2: Mineurs principaux > 0
  for (k in 1:n) {
    delta_k <- det(A[1:k, 1:k, drop=FALSE])
    if (delta_k <= 0) {
      return(list(possible=FALSE, raison=paste("Δ_", k, " = ", delta_k, " ≤ 0", sep="")))
    }
  }
  
  return(list(possible=TRUE, raison="Matrice symétrique définie positive"))
}

verif <- verifier_cholesky(K)
cat("\nVérification pour Cholesky:\n")
cat("Possible:", verif$possible, "-", verif$raison, "\n")

# Algorithme de Cholesky
cholesky <- function(A) {
  n <- nrow(A)
  R <- matrix(0, n, n)
  
  for (k in 1:n) {
    # r_kk = sqrt(a_kk - sum_{j=1}^{k-1} r²_kj)
    if (k == 1) {
      R[k,k] <- sqrt(A[k,k])
    } else {
      R[k,k] <- sqrt(A[k,k] - sum(R[k, 1:(k-1)]^2))
    }
    
    # Pour i = k+1, ..., n
    if (k < n) {
      for (i in (k+1):n) {
        # r_ik = (1/r_kk) * (a_ik - sum_{j=1}^{k-1} r_ij*r_kj)
        if (k == 1) {
          R[i,k] <- A[i,k] / R[k,k]
        } else {
          R[i,k] <- (A[i,k] - sum(R[i, 1:(k-1)] * R[k, 1:(k-1)])) / R[k,k]
        }
      }
    }
  }
  return(R)
}

R_chol <- cholesky(K)
cat("\nDécomposition de Cholesky (K = R*R^T):\n")
cat("Matrice R:\n")
print(R_chol)

# Vérification: R * R^T = K
cat("\nVérification R*R^T = K:\n")
print(R_chol %*% t(R_chol))

# Résolution avec Cholesky: AX = b ⟺ R(R^T X) = b ⟺ {RY = b, R^T X = Y}
solve_cholesky <- function(R, b) {
  n <- nrow(R)
  
  # 1. Résolution RY = b
  y <- rep(0, n)
  for (i in 1:n) {
    if (i == 1) {
      y[i] <- b[i] / R[i,i]
    } else {
      y[i] <- (b[i] - sum(R[i, 1:(i-1)] * y[1:(i-1)])) / R[i,i]
    }
  }
  
  # 2. Résolution R^T X = Y
  x <- rep(0, n)
  RT <- t(R)
  for (i in n:1) {
    if (i == n) {
      x[i] <- y[i] / RT[i,i]
    } else {
      x[i] <- (y[i] - sum(RT[i, (i+1):n] * x[(i+1):n])) / RT[i,i]
    }
  }
  return(x)
}

sol_chol <- solve_cholesky(R_chol, F)
cat("\nSolution par Cholesky:\n")
print(sol_chol)

# Calcul du déterminant avec Cholesky: det(A) = (prod r_ii)²
det_chol <- prod(diag(R_chol))^2
cat("\nDéterminant de K (via Cholesky):", det_chol, "\n")

# --- Comparaison des méthodes ---
cat("\n=== COMPARAISON DES SOLUTIONS ===\n")
cat("Gauss ordinaire:     ", sol_gauss, "\n")
cat("Pivot partiel:       ", res_pivot$solution, "\n")
cat("Décomposition LU:    ", sol_LU, "\n")
cat("Cholesky:            ", sol_chol, "\n")
cat("\nSolution R (solve): ", solve(K, F), "\n")

# Calcul du nombre d'opérations
n <- 4
cat("\n=== COMPLEXITÉ (n =", n, ") ===\n")
cat("Gauss:    ", round(2*n^3/3), "opérations\n")
cat("Cholesky: ", round(n^3/3), "opérations (2× plus rapide!)\n")

# =================== VISUALISATION COMPARATIVE ===================

# Mass numbers
masses <- 1:4

# Solutions from different methods
solutions <- list(
  "Gauss ordinaire" = sol_gauss,
  "Pivot partiel"   = res_pivot$solution,
  "LU"             = sol_LU,
  "Cholesky"       = sol_chol
)

# Set up colors for each method
colors <- c("skyblue", "orange", "green", "purple")

# Width of bars and spacing
bar_width <- 0.2
space_between <- 0.1

# Create a blank plot
plot(1, type="n",
     xlim=c(0.5, 4 + 0.5),
     ylim=c(0, max(unlist(solutions)) * 1.2),
     xaxt="n", xlab="Masse", ylab="Déplacement (x)",
     main="Comparaison des déplacements des masses par méthode")

axis(1, at=1:4, labels=1:4)  # Mass numbers

# Add bars for each method
for (i in 1:length(solutions)) {
  displacement <- solutions[[i]]
  # Shift bars slightly for visibility
  x_positions <- (1:4) - 0.3 + (i-1) * (bar_width + space_between)
  rect(xleft = x_positions,
       ybottom = 0,
       xright = x_positions + bar_width,
       ytop = displacement,
       col = colors[i],
       border = "black")
  # Add values above bars
  text(x = x_positions + bar_width/2,
       y = displacement,
       labels = round(displacement, 2),
       pos = 3, cex = 0.8)
}

# Add legend
legend("topright", legend=names(solutions), fill=colors, border="black")

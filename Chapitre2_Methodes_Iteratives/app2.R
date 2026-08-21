# ============================================================================
# CHAPITRE 2: RÉSOLUTION DES SYSTÈMES LINÉAIRES (MÉTHODES ITÉRATIVES)
# ============================================================================

# --- Fonction pour créer une matrice exemple (si K et F ne sont pas définis) ---
creer_systeme_exemple <- function(n=4) {
  # Création d'une matrice à diagonale dominante pour assurer la convergence
  A <- matrix(runif(n*n, 1, 5), n, n)
  diag(A) <- rowSums(abs(A)) + 1  # Rend la matrice à diagonale dominante
  b <- runif(n, 1, 10)
  return(list(A=A, b=b))
}

# Créer un système exemple si K et F ne sont pas définis
if (!exists("K") || !exists("F")) {
  exemple <- creer_systeme_exemple(4)
  K <- exemple$A
  F <- exemple$b
  cat("Système exemple créé pour la démonstration\n")
}

cat("\n\n### CHAPITRE 2: MÉTHODES ITÉRATIVES ###\n")
cat("Matrice K:\n")
print(K)
cat("\nVecteur F:\n")
print(F)

# --- Méthode 2.1: Jacobi (version améliorée) ---
jacobi <- function(A, b, x0, tol=1e-6, max_iter=1000, trace=FALSE) {
  n <- length(b)
  x <- x0
  iter_history <- matrix(0, max_iter, n)
  norm_history <- numeric(max_iter)
  
  # Pré-calcul de l'inverse de la diagonale (plus efficace)
  D_inv <- diag(1/diag(A))
  R <- A - diag(diag(A))
  
  for (k in 1:max_iter) {
    x_new <- D_inv %*% (b - R %*% x)
    iter_history[k, ] <- x_new
    norm_history[k] <- max(abs(x_new - x))
    
    if (norm_history[k] < tol) {
      if (trace) {
        return(list(
          solution = x_new,
          iterations = k,
          history = iter_history[1:k, ],
          norms = norm_history[1:k],
          converged = TRUE
        ))
      }
      cat(sprintf("Jacobi converge en %d itérations (tol=%.0e)\n", k, tol))
      return(x_new)
    }
    x <- x_new
  }
  warning(sprintf("Jacobi: nombre maximal d'itérations (%d) atteint", max_iter))
  if (trace) {
    return(list(
      solution = x,
      iterations = max_iter,
      history = iter_history,
      norms = norm_history,
      converged = FALSE
    ))
  }
  return(x)
}

# --- Méthode 2.2: Gauss-Seidel (version améliorée) ---
gauss_seidel <- function(A, b, x0, tol=1e-6, max_iter=1000, trace=FALSE) {
  n <- length(b)
  x <- x0
  iter_history <- matrix(0, max_iter, n)
  norm_history <- numeric(max_iter)
  
  for (k in 1:max_iter) {
    x_old <- x
    iter_history[k, ] <- x
    
    for (i in 1:n) {
      sigma <- 0
      if (i > 1) sigma <- sigma + sum(A[i, 1:(i-1)] * x[1:(i-1)])
      if (i < n) sigma <- sigma + sum(A[i, (i+1):n] * x[(i+1):n])
      x[i] <- (b[i] - sigma) / A[i,i]
    }
    
    norm_history[k] <- max(abs(x - x_old))
    
    if (norm_history[k] < tol) {
      if (trace) {
        return(list(
          solution = x,
          iterations = k,
          history = iter_history[1:k, ],
          norms = norm_history[1:k],
          converged = TRUE
        ))
      }
      cat(sprintf("Gauss-Seidel converge en %d itérations (tol=%.0e)\n", k, tol))
      return(x)
    }
  }
  warning(sprintf("Gauss-Seidel: nombre maximal d'itérations (%d) atteint", max_iter))
  if (trace) {
    return(list(
      solution = x,
      iterations = max_iter,
      history = iter_history,
      norms = norm_history,
      converged = FALSE
    ))
  }
  return(x)
}

# --- Méthode 2.3: Relaxation (SOR) ---
relaxation_SOR <- function(A, b, omega, x0, tol=1e-6, max_iter=1000, trace=FALSE) {
  if (omega <= 0 || omega >= 2) {
    warning("Le paramètre omega devrait être dans ]0, 2[ pour la convergence")
  }
  
  n <- length(b)
  x <- x0
  iter_history <- matrix(0, max_iter, n)
  norm_history <- numeric(max_iter)
  
  for (k in 1:max_iter) {
    x_old <- x
    iter_history[k, ] <- x
    
    for (i in 1:n) {
      sigma <- 0
      if (i > 1) sigma <- sigma + sum(A[i, 1:(i-1)] * x[1:(i-1)])
      if (i < n) sigma <- sigma + sum(A[i, (i+1):n] * x[(i+1):n])
      x[i] <- (1 - omega) * x[i] + (omega / A[i,i]) * (b[i] - sigma)
    }
    
    norm_history[k] <- max(abs(x - x_old))
    
    if (norm_history[k] < tol) {
      if (trace) {
        return(list(
          solution = x,
          iterations = k,
          history = iter_history[1:k, ],
          norms = norm_history[1:k],
          converged = TRUE
        ))
      }
      cat(sprintf("SOR (ω=%.2f) converge en %d itérations (tol=%.0e)\n", omega, k, tol))
      return(x)
    }
  }
  warning(sprintf("SOR: nombre maximal d'itérations (%d) atteint", max_iter))
  if (trace) {
    return(list(
      solution = x,
      iterations = max_iter,
      history = iter_history,
      norms = norm_history,
      converged = FALSE
    ))
  }
  return(x)
}

# ============================================================================
# PARTIE VISUALISATION (À UTILISER POUR VOTRE RAPPORT)
# ============================================================================

# --- Exécution des méthodes avec traçage ---
cat("\n" + strrep("=", 60) + "\n")
cat("EXÉCUTION DES MÉTHODES ITÉRATIVES\n")
cat(strrep("=", 60) + "\n\n")

x0 <- rep(0, length(F))

# Exécuter les méthodes avec traçage
sol_jacobi <- jacobi(K, F, x0, tol=1e-6, trace=TRUE)
sol_gs <- gauss_seidel(K, F, x0, tol=1e-6, trace=TRUE)
sol_sor <- relaxation_SOR(K, F, omega=1.2, x0, tol=1e-6, trace=TRUE)

# --- Fonction pour la visualisation ---
creer_visualisations <- function(jacobi_res, gs_res, sor_res, omega=1.2) {
  # Définir les paramètres graphiques
  old_par <- par(no.readonly = TRUE)
  par(mfrow=c(2, 2), mar=c(4, 4, 2, 2), oma=c(0, 0, 2, 0))
  
  # 1. Comparaison de la convergence (norme de l'erreur)
  plot(jacobi_res$norms, type="l", col="blue", lwd=2,
       xlab="Itération", ylab="Norme ∞ de l'erreur",
       main="Convergence des méthodes",
       ylim=c(1e-10, max(jacobi_res$norms[1], gs_res$norms[1], sor_res$norms[1])),
       log="y")
  lines(gs_res$norms, col="red", lwd=2)
  lines(sor_res$norms, col="green", lwd=2)
  abline(h=1e-6, col="gray", lty=2)
  legend("topright", 
         legend=c(sprintf("Jacobi (%d itérations)", jacobi_res$iterations),
                 sprintf("Gauss-Seidel (%d itérations)", gs_res$iterations),
                 sprintf("SOR ω=%.1f (%d itérations)", omega, sor_res$iterations)),
         col=c("blue", "red", "green"), lwd=2, bty="n", cex=0.8)
  
  # 2. Évolution des solutions pour Jacobi
  matplot(jacobi_res$history, type="l", lty=1, col=1:4, lwd=2,
          xlab="Itération", ylab="Valeur de x",
          main="Évolution des solutions - Jacobi")
  legend("right", legend=paste("x", 1:4, sep=""), 
         col=1:4, lwd=2, bty="n", cex=0.7)
  
  # 3. Comparaison des solutions finales
  n_vars <- length(jacobi_res$solution)
  solutions <- cbind(jacobi_res$solution, gs_res$solution, sor_res$solution)
  colnames(solutions) <- c("Jacobi", "Gauss-Seidel", "SOR")
  
  barplot(t(solutions), beside=TRUE, col=c("blue", "red", "green"),
          ylab="Valeur", xlab="Variable",
          main="Comparaison des solutions finales",
          legend.text=colnames(solutions),
          args.legend=list(x="topright", bty="n", cex=0.8))
  
  # 4. Vitesse de convergence (ratio de réduction)
  jacobi_ratio <- jacobi_res$norms[-1] / jacobi_res$norms[-length(jacobi_res$norms)]
  gs_ratio <- gs_res$norms[-1] / gs_res$norms[-length(gs_res$norms)]
  sor_ratio <- sor_res$norms[-1] / sor_res$norms[-length(sor_res$norms)]
  
  plot(jacobi_ratio, type="l", col="blue", lwd=2,
       xlab="Itération", ylab="Ratio de convergence",
       main="Vitesse de convergence",
       ylim=c(0, 1.1))
  lines(gs_ratio, col="red", lwd=2)
  lines(sor_ratio, col="green", lwd=2)
  abline(h=1, col="gray", lty=2)
  legend("topright", legend=c("Jacobi", "Gauss-Seidel", "SOR"),
         col=c("blue", "red", "green"), lwd=2, bty="n", cex=0.8)
  
  title(sprintf("Analyse comparative des méthodes itératives - Système %dx%d", 
                n_vars, n_vars), outer=TRUE, cex.main=1.2)
  
  # Restaurer les paramètres graphiques
  par(old_par)
  
  # Retourner les résultats pour l'analyse
  return(solutions)
}

# --- Exécuter les visualisations ---
cat("\nGénération des visualisations...\n")
solutions_comparatives <- creer_visualisations(sol_jacobi, sol_gs, sol_sor, omega=1.2)

# --- Sauvegarde du graphique pour votre rapport ---
sauvegarder_graphique <- function(nom_fichier="comparaison_methodes_iteratives.png") {
  png(nom_fichier, width=1200, height=800, res=150)
  creer_visualisations(sol_jacobi, sol_gs, sol_sor, omega=1.2)
  dev.off()
  cat(sprintf("\nGraphique sauvegardé sous '%s'\n", nom_fichier))
  cat("Vous pouvez l'ajouter à votre rapport.\n")
}

# Sauvegarder le graphique (décommenter pour utiliser)
# sauvegarder_graphique()

# --- Affichage des résultats numériques ---
cat("\n" + strrep("=", 60) + "\n")
cat("RÉSULTATS NUMÉRIQUES\n")
cat(strrep("=", 60) + "\n")

cat("\n1. Solution par Jacobi:\n")
print(sol_jacobi$solution)

cat("\n2. Solution par Gauss-Seidel:\n")
print(sol_gs$solution)

cat("\n3. Solution par SOR (ω=1.2):\n")
print(sol_sor$solution)

# --- Analyse de la convergence ---
cat("\n" + strrep("=", 60) + "\n")
cat("ANALYSE DE CONVERGENCE\n")
cat(strrep("=", 60) + "\n")

# Calcul des erreurs relatives
sol_exacte <- solve(K, F)  # Solution de référence

erreur_jacobi <- norm(sol_jacobi$solution - sol_exacte, "2") / norm(sol_exacte, "2")
erreur_gs <- norm(sol_gs$solution - sol_exacte, "2") / norm(sol_exacte, "2")
erreur_sor <- norm(sol_sor$solution - sol_exacte, "2") / norm(sol_exacte, "2")

cat(sprintf("\nErreur relative (norme L2):\n"))
cat(sprintf("  Jacobi:      %.2e\n", erreur_jacobi))
cat(sprintf("  Gauss-Seidel: %.2e\n", erreur_gs))
cat(sprintf("  SOR (ω=1.2):  %.2e\n", erreur_sor))

cat(sprintf("\nNombre d'itérations nécessaires:\n"))
cat(sprintf("  Jacobi:      %d\n", sol_jacobi$iterations))
cat(sprintf("  Gauss-Seidel: %d\n", sol_gs$iterations))
cat(sprintf("  SOR (ω=1.2):  %d\n", sol_sor$iterations))

cat("\n" + strrep("=", 60) + "\n")
cat("INSTRUCTIONS POUR LE RAPPORT:\n")
cat(strrep("=", 60) + "\n")
cat("1. Exécutez le code pour générer les graphiques\n")
cat("2. Utilisez la fonction sauvegarder_graphique() pour exporter\n")
cat("3. Le graphique comparera les 3 méthodes itératives\n")
cat("4. Incluez le graphique et les résultats dans votre rapport\n")
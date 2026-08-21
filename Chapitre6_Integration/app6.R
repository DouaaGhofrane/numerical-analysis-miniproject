# ============================================================================
# CHAPITRE 6: INTÉGRATION NUMÉRIQUE
# ============================================================================
cat("\n\n### CHAPITRE 6: INTÉGRATION NUMÉRIQUE ###\n")

# --- Fonction énergie du système ---
energie <- function(x) 2 * x^2  # Exemple : E = 2*x^2

# --- Méthode 6.1: Rectangle ---
rectangle <- function(f, a, b, n) {
  h <- (b - a) / n
  x <- seq(a, b-h, by=h)
  return(h * sum(f(x)))
}
int_rect <- rectangle(energie, 0, 2, 100)
cat(sprintf("\nIntégrale par méthode des rectangles: %.6f\n", int_rect))

# --- Méthode 6.2: Trapèzes simple ---
trapezes_simple <- function(f, a, b) {
  return((b - a) * (f(a) + f(b)) / 2)
}
int_trap_simple <- trapezes_simple(energie, 0, 2)
cat(sprintf("Intégrale par trapèzes simple: %.6f\n", int_trap_simple))

# --- Méthode 6.3: Simpson simple ---
simpson_simple <- function(f, a, b) {
  m <- (a + b) / 2
  return((b - a) / 6 * (f(a) + 4*f(m) + f(b)))
}
int_simp_simple <- simpson_simple(energie, 0, 2)
cat(sprintf("Intégrale par Simpson simple: %.6f\n", int_simp_simple))

# --- Méthode 6.4: Trapèzes composite ---
trapezes_composite <- function(f, a, b, n) {
  h <- (b - a) / n
  x <- seq(a, b, by=h)
  return(h * (f(a)/2 + sum(f(x[2:n])) + f(b)/2))
}
int_trap_comp <- trapezes_composite(energie, 0, 2, 100)
cat(sprintf("Intégrale par trapèzes composite (n=100): %.6f\n", int_trap_comp))

# --- Méthode 6.5: Simpson composite ---
simpson_composite <- function(f, a, b, n) {
  if (n %% 2 != 0) n <- n + 1  # n doit être pair
  h <- (b - a) / n
  x <- seq(a, b, by=h)
  impairs <- seq(2, n, by=2)
  pairs <- seq(3, n-1, by=2)
  return(h/3 * (f(a) + 4*sum(f(x[impairs])) + 2*sum(f(x[pairs])) + f(b)))
}
int_simp_comp <- simpson_composite(energie, 0, 2, 100)
cat(sprintf("Intégrale par Simpson composite (n=100): %.6f\n", int_simp_comp))

# --- Valeur exacte ---
valeur_exacte <- 2 * (2^3) / 3
cat(sprintf("\nValeur exacte: %.6f\n", valeur_exacte))

# ============================================================================
# VISUALISATION COMPARATIVE
# ============================================================================
cat("\nGénération du graphique comparatif...\n")

integrations <- c(int_rect, int_trap_simple, int_simp_simple, int_trap_comp, int_simp_comp)
methodes <- c("Rectangles","Trapèzes simple","Simpson simple","Trapèzes comp.","Simpson comp.")
erreurs <- abs(integrations - valeur_exacte)

# Graphique barre des valeurs calculées
barplot(integrations, names.arg=methodes, col="skyblue",
        ylim=c(0, max(c(integrations,valeur_exacte))*1.1),
        main="Comparaison des méthodes d'intégration",
        ylab="Valeur calculée")
abline(h=valeur_exacte, col="red", lwd=2, lty=2)
text(3.5, valeur_exacte+0.2, labels="Valeur exacte", col="red")

# Graphique des erreurs relatives
plot(erreurs, type="b", pch=19, col="darkgreen", xaxt="n",
     xlab="Méthode", ylab="Erreur absolue", main="Erreur des méthodes d'intégration")
axis(1, at=1:length(methodes), labels=methodes, las=2)

cat("\nGraphiques comparatifs générés: valeur intégrale et erreur absolue.\n")

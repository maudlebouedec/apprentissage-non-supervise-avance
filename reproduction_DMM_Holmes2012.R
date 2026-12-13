###############################################################################
#  Reproduction des travaux de Holmes, Harris & Quince (2012)
#  "Dirichlet Multinomial Mixtures: Generative Models for Microbial Metagenomics"
#  PLoS ONE 7(2): e30126
#
#  Contenu
#    0. Configuration et packages
#    1. Données Twins : chargement et statistiques descriptives
#    2. Fonctions maison (log-évidence, gradient, hessienne, Laplace, AUC...)
#    3. Choix du nombre de composantes K (Figure 1)
#    4. Description des composantes (pi, theta, Table 1)
#    5. NMDS (Figure 2) et heat map (Figure 3)
#    6. Lean vs Obese : modèles par classe, test de classe, Table 4, Megasphaera
#    7. Classifieur génératif vs forêts aléatoires (Table 2, Figure 5)
#         + extension : validation croisée groupée par individu
#    8. Données IBD (à fournir : elles ne sont pas dans le package)
#    9. Implémentation EM écrite à la main, validée contre le package
#   10. Petite étude de simulation : DMM vs k-means
#   11. Récapitulatif comparé aux valeurs de l'article
#
#  Notations (celles de l'article) : X = matrice de comptages N x S,
#  alpha_k = theta_k * m_k, pi = poids du mélange, tau_ik = E[z_ik].
#
#  Remarques importantes
#   - Les fits sont aléatoires (initialisation) : fixez la graine, et
#     comparez les composantes à un réordonnement près.
#   - Les calculs de la section 7 (validation croisée) sont longs.
###############################################################################


## 0. CONFIGURATION ###########################################################

for (p in c("MASS", "randomForest"))
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!requireNamespace("DirichletMultinomial", quietly = TRUE))
  BiocManager::install("DirichletMultinomial")

library(DirichletMultinomial)
library(MASS)           # isoMDS (NMDS) et mvrnorm
library(randomForest)
library(parallel)

set.seed(2026)

RECALCULER <- FALSE     # TRUE : ignore les résultats mis en cache sur disque
NCORES <- if (.Platform$OS.type == "windows") 1L else max(1L, detectCores() - 1L)
DIR_OUT <- "resultats_dmm"
dir.create(DIR_OUT, showWarnings = FALSE)

# Hyperparamètres Gamma(eta, nu) sur les alpha_jk.
NU  <- 0.1
ETA <- 0.1

# Mise en cache : évite de refaire les calculs longs.
cached <- function(nom, expr) {
  f <- file.path(DIR_OUT, paste0(nom, ".rds"))
  if (file.exists(f) && !RECALCULER) return(readRDS(f))
  v <- expr
  saveRDS(v, f)
  v
}

pdf(file.path(DIR_OUT, "figures_dmm.pdf"), width = 10, height = 7)


## 1. DONNÉES TWINS ###########################################################

fl <- system.file(package = "DirichletMultinomial", "extdata", "Twins.csv")
count <- t(as.matrix(read.csv(fl, row.names = 1)))       # échantillons x taxons

fl <- system.file(package = "DirichletMultinomial", "extdata", "TwinStudy.t")
pheno0 <- scan(fl, quiet = TRUE)                          # 0, 1, 2
lvls <- c("Lean", "Obese", "Overwt")
pheno <- factor(lvls[pheno0 + 1], levels = lvls)
names(pheno) <- rownames(count)

N <- nrow(count); S <- ncol(count)
J <- rowSums(count)                                       # profondeurs
cat("Dimensions :", N, "x", S, " (article : 278 echantillons, 129 genres + Unknown)\n")
cat("Total de lectures :", sum(J), " (article : 570 851)\n")
cat("Profondeur min / mediane / max :", min(J), median(J), max(J),
    " (article : 53 / 1599 / 10585)\n")
cat("Genres observes par echantillon (min / mediane / max) :",
    paste(range(rowSums(count > 0)), collapse = " - "), "/",
    median(rowSums(count > 0)), " (article : 12-50, mediane 28)\n")
print(table(pheno))                                       # 61 / 193 / 24

# Identifiant d'individu : "TS100" et "TS100.2" sont deux prélèvements du même individu
individu <- sub("\\.2$", "", rownames(count))
cat("Nombre d'individus distincts :", length(unique(individu)),
    " (article : 154 individus, deux prélèvements chacun)\n")

par(mfrow = c(1, 2))
hist(J, breaks = 40, main = "Profondeur de sequencage", xlab = "Lectures par echantillon")
plot(density(log10(colSums(count))), main = "Representation des taxons",
     xlab = "log10(lectures par taxon)")
par(mfrow = c(1, 1))


## 2. FONCTIONS MAISON ########################################################

# log B(alpha + x) - log B(alpha) pour chaque echantillon (lignes de X) et
# chaque composante (colonnes de A, S x K). C'est la log-densité marginale
# d'un échantillon, SANS le coefficient multinomial J! / prod(x!) (qui est
# commun à tous les modèles et disparaît des rapports).
log_evid_mat <- function(X, A) {
  K <- ncol(A); Jv <- rowSums(X)
  out <- matrix(0, nrow(X), K)
  for (k in seq_len(K)) {
    a <- A[, k]; a0 <- sum(a)
    out[, k] <- lgamma(a0) - lgamma(a0 + Jv) +
      rowSums(lgamma(sweep(X, 2, a, "+"))) - sum(lgamma(a))
  }
  out
}

# Étape E (équation 12) avec log-somme-exp : responsabilités tau et log-vraisemblance.
resp <- function(X, A, pi) {
  L <- log_evid_mat(X, A) + rep(log(pi), each = nrow(X))
  m <- apply(L, 1, max)
  w <- exp(L - m)
  list(tau = w / rowSums(w), ll = sum(m + log(rowSums(w))))
}

# Critère de l'étape M pour UNE composante, en lambda = log(alpha) (à MINIMISER)
negQ <- function(lam, X, tau, nu = NU, eta = ETA) {
  a <- exp(lam); a0 <- sum(a); Jv <- rowSums(X)
  v <- sum(tau * (lgamma(a0) - lgamma(a0 + Jv))) +
    sum(tau * rowSums(lgamma(sweep(X, 2, a, "+")))) -
    sum(tau) * sum(lgamma(a))
  -(v - nu * a0 + eta * sum(lam))
}

# Son gradient analytique
grad_neg <- function(lam, X, tau, nu = NU, eta = ETA) {
  a <- exp(lam); a0 <- sum(a); C <- a0 + rowSums(X); Nk <- sum(tau)
  aj <- colSums(tau * digamma(sweep(X, 2, a, "+"))) - sum(tau * digamma(C)) -
    Nk * digamma(a) + Nk * digamma(a0)
  -(a * aj - nu * a + eta)
}

# Hessienne (S x S) de moins le critère ci-dessus, en lambda (formules de
# l'article, validées numériquement par différences finies).
hess_block <- function(X, a, tau, nu = NU) {
  a0 <- sum(a); C <- a0 + rowSums(X); Nk <- sum(tau)
  Xa <- sweep(X, 2, a, "+")
  aj <- colSums(tau * digamma(Xa)) - sum(tau * digamma(C)) - Nk * digamma(a) + Nk * digamma(a0)
  bj <- colSums(tau * trigamma(Xa)) - Nk * trigamma(a)
  s  <- Nk * trigamma(a0) - sum(tau * trigamma(C))
  -outer(a, a) * s - diag(a * aj + a^2 * bj - nu * a, nrow = length(a))
}

# Approximation de Laplace de l'opposé de la log-évidence (plus petit = meilleur).
# `fit` : liste(alpha = matrice S x K, pi = vecteur). `coef = TRUE` ajoute le
# coefficient multinomial (constante identique pour tous les K).
# Rappel : la hessienne est celle de l'objectif complété de l'EM, comme dans
# l'article ; les blocs entre composantes et la contrainte sum(pi)=1 sont ignorés.
laplace_own <- function(X, fit, nu = NU, eta = ETA, coef = FALSE) {
  A <- fit$alpha; pi <- fit$pi; K <- ncol(A); S <- nrow(A)
  r <- resp(X, A, pi); ll <- r$ll
  if (coef) ll <- ll + sum(lfactorial(rowSums(X)) - rowSums(lfactorial(X)))
  lprior <- -K * S * lgamma(eta) + K * S * eta * log(nu) - nu * sum(A) + eta * sum(log(A))
  logdet <- sum(log(colSums(r$tau) / pi^2))                 # bloc des pi
  for (k in seq_len(K)) {
    d <- determinant(hess_block(X, A[, k], r$tau[, k], nu), logarithm = TRUE)
    if (d$sign < 0) warning("hessienne non definie positive (composante ", k, ")")
    logdet <- logdet + as.numeric(d$modulus)
  }
  M <- K * S + K
  -(ll + lprior + M / 2 * log(2 * base::pi) - 0.5 * logdet)
}

# Convertit un objet DMN du package en liste (alpha, pi)
as_list_fit <- function(f) list(alpha = fitted(f), pi = mixturewt(f)$pi)

# Distance de Bray-Curtis entre lignes de proportions
bray <- function(M) {
  n <- nrow(M); D <- matrix(0, n, n)
  for (i in seq_len(n - 1)) for (j in (i + 1):n)
    D[i, j] <- D[j, i] <- 1 - sum(pmin(M[i, ], M[j, ]))
  D
}

# AUC (Mann-Whitney) et courbe ROC ; y = 1 pour "Obese"
auc <- function(score, y) {
  r <- rank(score); n1 <- sum(y == 1); n0 <- sum(y == 0)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
roc_curve <- function(score, y) {
  o <- order(score, decreasing = TRUE); y <- y[o]
  data.frame(fpr = c(0, cumsum(1 - y) / sum(1 - y)), tpr = c(0, cumsum(y) / sum(y)))
}

# Matrice de confusion (lignes : vrai ; colonnes : prédit) au seuil 0,5
confusion <- function(prob, truth, thr = 0.5) {
  table(vrai = factor(truth, c("Lean", "Obese")),
        predit = factor(ifelse(prob >= thr, "Obese", "Lean"), c("Lean", "Obese")))
}

# Log-densité marginale d'un nouvel échantillon y sous un mélange (alpha, pi)
log_marg_sample <- function(A, pi, y) {
  lk <- sapply(seq_len(ncol(A)), function(k) {
    a <- A[, k]; a0 <- sum(a)
    lgamma(a0) - lgamma(a0 + sum(y)) + sum(lgamma(a + y) - lgamma(a))
  })
  v <- log(pi) + lk; m <- max(v); m + log(sum(exp(v - m)))
}


## 3. CHOIX DU NOMBRE DE COMPOSANTES (FIGURE 1) ###############################

# Ajustement de mélanges à K = 1..7 composantes (EM + BFGS, via le package)
fit <- cached("fit_twins_K1_7",
              mclapply(1:7, function(k) dmn(count, k, verbose = FALSE, seed = 1),
                       mc.cores = NCORES))

lplc <- sapply(fit, laplace)        # opposé de la log-évidence (Laplace)
aic  <- sapply(fit, AIC)
bic  <- sapply(fit, BIC)
print(round(rbind(Laplace = lplc, AIC = aic, BIC = bic)))
K_best <- which.min(lplc)
cat("K optimal (Laplace) :", K_best, " (article : 4)\n")
cat("Ecart Laplace entre K=3 et K=4 :", round(lplc[3] - lplc[4]), " (article : 41)\n")

plot(1:7, lplc, type = "b", pch = 19, xlab = "Nombre de composantes K",
     ylab = "Opposé de la log-évidence (Laplace)", main = "Figure 1 : ajustement du modèle")
points(K_best, lplc[K_best], pch = 19, col = "red", cex = 1.5)

best <- fit[[K_best]]

lap_k <- sapply(fit, laplace)
bic_k <- sapply(fit, BIC)
ent_k <- sapply(fit, function(f) { tau <- mixture(f); -sum(tau * log(pmax(tau, 1e-300))) })
icl_k <- bic_k + ent_k
rel <- function(v) v - min(v)                    # écart au meilleur K

pdf(file.path(DIR_OUT, "fig_criteres.pdf"), width = 10, height = 4.5)
par(mfrow = c(1, 2), mar = c(5, 5, 3, 1), cex.lab = 1.4, cex.axis = 1.2, cex.main = 1.4)
plot(1:7, rel(lap_k), type = "b", pch = 19, lwd = 2, col = "#0F5C63",
     xlab = "Nombre de composantes K", ylab = "Écart au minimum", main = "Laplace")
matplot(1:7, cbind(rel(bic_k), rel(icl_k)), type = "b", pch = 19, lty = 1:2, lwd = 2,
        col = c("#A94F1D", "grey40"), xlab = "Nombre de composantes K",
        ylab = "Écart au minimum", main = "BIC et ICL")
legend("topleft", c("BIC", "ICL"), col = c("#A94F1D", "grey40"), lty = 1:2, lwd = 2, bty = "n")
dev.off()


## 4. COMPOSANTES : poids, dispersion, Table 1 ################################

# Les composantes sont numérotées arbitrairement. On les range dans l'ordre de
# l'article (pi = 0,22 0,31 0,30 0,17 ; theta = 30,2 52,0 53,3 18,7).
mw <- mixturewt(best)
print(mw)
ordre <- seq_len(K_best)
if (K_best == 4) {
  pi_art <- c(.22, .31, .30, .17); th_art <- c(30.2, 52.0, 53.3, 18.7)
  cand <- sapply(1:4, function(k) which.min(abs(mw$pi - pi_art[k]) + abs(mw$theta - th_art[k]) / 100))
  if (!anyDuplicated(cand)) ordre <- cand
  else warning("alignement automatique impossible : autre optimum local ? Essayez une autre graine.")
}
cat("Poids pi et dispersions theta, dans l'ordre de l'article :\n")
print(round(mw[ordre, ], 2))

# Moyennes m_kj (alpha normalisé) de la référence (K=1) et des composantes
p0 <- fitted(fit[[1]], scale = TRUE)
p4 <- fitted(best, scale = TRUE)[, ordre, drop = FALSE]
colnames(p4) <- paste0("m", seq_len(K_best))

# Écart à la référence : somme des |m_kj - m_0j| (0 à 200 %)
meandiff <- colSums(abs(p4 - as.vector(p0)))
cat("Ecart a la reference par composante (%) :", round(100 * meandiff),
    " total :", round(100 * sum(meandiff)), " (article : 34 26 51 47, total 158)\n")

# Table 1 : genres classés par contribution à l'écart total
diff_j <- rowSums(abs(p4 - as.vector(p0)))
o <- order(diff_j, decreasing = TRUE)
table1 <- data.frame(m0 = 100 * p0[o], 100 * p4[o, ], Diff = 100 * diff_j[o],
                     C.Diff = 100 * cumsum(diff_j[o]) / sum(diff_j))
print(round(head(table1, 30), 2))
write.csv(round(table1, 3), file.path(DIR_OUT, "table1_composantes.csv"))

# Affectation de chaque échantillon à sa composante la plus probable (variable e)
e_raw <- mixture(best, assign = TRUE)
e <- match(e_raw, ordre)                      # renumérotation dans l'ordre de l'article



## 6. LEAN VS OBESE ###########################################################

lean  <- count[pheno == "Lean", ]
obese <- count[pheno == "Obese", ]
lo    <- count[pheno %in% c("Lean", "Obese"), ]

# 6.1 Un mélange par classe : K choisi par Laplace (article : Lean 1, Obese 3)
fit_class <- function(X, kmax) cached(paste0("fitclass_", nrow(X), "_", kmax),
  mclapply(1:kmax, function(k) dmn(X, k, verbose = FALSE, seed = 1), mc.cores = NCORES))
lean_fits  <- fit_class(lean, 3)
obese_fits <- fit_class(obese, 4)
lap_lean  <- sapply(lean_fits, laplace);  lap_obese <- sapply(obese_fits, laplace)
cat("Laplace Lean  K=1..3 :", round(lap_lean), "\n")
cat("Laplace Obese K=1..4 :", round(lap_obese), "\n")
lean_best  <- lean_fits[[which.min(lap_lean)]]
obese_best <- obese_fits[[which.min(lap_obese)]]
cat("K retenus : Lean", which.min(lap_lean), "Obese", which.min(lap_obese),
    " (article : 1 et 3)\n")

# 6.2 Les deux classes diffèrent-elles ? (modèles séparés vs modèle commun)
lo_fits <- fit_class(lo, 6)
lap_lo  <- min(sapply(lo_fits, laplace))
lap_sep <- min(lap_lean) + min(lap_obese)
cat("Ajustement separe :", round(lap_sep), " commun :", round(lap_lo),
    " (article : 35640 contre 35385 ; plus petit = meilleur)\n")

# 6.3 Correspondance entre composantes de classe et composantes globales
# (distance de Bray-Curtis entre vecteurs moyens)
m_lean  <- fitted(lean_best,  scale = TRUE)
m_obese <- fitted(obese_best, scale = TRUE)
m_glob  <- p4
corresp <- function(m_cl) apply(m_cl, 2, function(v)
  which.min(sapply(1:ncol(m_glob), function(k) 1 - sum(pmin(v, m_glob[, k])))))
cat("Composantes globales les plus proches - Lean :", corresp(m_lean),
    "; Obese :", corresp(m_obese), " (article : Lean -> 2 ; Obese -> 3, 1, 4)\n")

# 6.4 Table 4 : répartition des phénotypes dans les clusters
tab4 <- round(100 * prop.table(table(Phenotype = pheno, Cluster = e), 1), 1)
print(tab4)    # article : Lean 6,6 60,7 24,6 8,2 ; Obese 25,9 21,2 33,2 19,7 ; Overwt 29,2 33,3 25,0 12,5

# 6.5 Test de classe sur la répartition entre clusters (non fait dans l'article)
print(chisq.test(table(droplevels(pheno[pheno != "Overwt"]), e[pheno != "Overwt"])))

# 6.6 Genres différentiellement abondants (exemple : Megasphaera)
# On tire log(alpha) ~ N(log(alpha_hat), H^-1) pour chaque composante (hessienne
# maison), on en déduit la composition moyenne du mélange, puis la probabilité
# a posteriori qu'un genre soit plus abondant chez les obèses.
# Approximation : l'incertitude sur pi et le bruit d'échantillonnage ne sont pas inclus.
tirages_moyenne <- function(X, fitpkg, B = 2000) {
  A <- fitted(fitpkg); pi <- mixturewt(fitpkg)$pi
  tau <- resp(X, A, pi)$tau
  res <- matrix(0, B, nrow(A))
  for (k in seq_len(ncol(A))) {
    H <- hess_block(X, A[, k], tau[, k])
    Sig <- tryCatch(solve(H), error = function(e) solve(H + 1e-6 * diag(nrow(H))))
    Sig <- (Sig + t(Sig)) / 2
    lam <- mvrnorm(B, log(A[, k]), Sig)
    al <- exp(lam)
    res <- res + pi[k] * al / rowSums(al)
  }
  res
}
dr_lean  <- tirages_moyenne(lean,  lean_best)
dr_obese <- tirages_moyenne(obese, obese_best)
p_obese_sup <- colMeans(dr_obese > dr_lean)        # P(genre plus abondant chez Obese)
names(p_obese_sup) <- colnames(count)
extremes <- sort(abs(p_obese_sup - 0.5), decreasing = TRUE)[1:10]
print(round(p_obese_sup[names(extremes)], 3))
cat("Megasphaera : P(Obese > Lean) =", round(p_obese_sup["Megasphaera"], 3),
    " (article : 0,97)\n")


## 7. CLASSIFIEUR GÉNÉRATIF VS FORÊTS ALÉATOIRES ##############################

cls <- as.character(pheno)
idx_lo <- which(cls %in% c("Lean", "Obese"))
y01 <- as.integer(cls[idx_lo] == "Obese")

# 7.1 Classifieur DMM par validation croisée (article : leave-one-out)
# Un mélange par classe (K fixé), probabilité P(c=1|Y) par la formule de Bayes
# (équation 16), a priori = fréquences des classes dans l'apprentissage.
prob_dmm_cv <- function(groupes, ks = c(Lean = 1, Obese = 3)) {
  un <- function(i) {
    tr  <- idx_lo[groupes[idx_lo] != groupes[i]]      # retire le groupe de i
    tr0 <- tr[cls[tr] == "Lean"]; tr1 <- tr[cls[tr] == "Obese"]
    f0 <- dmn(count[tr0, , drop = FALSE], ks[["Lean"]],  verbose = FALSE, seed = 1)
    f1 <- dmn(count[tr1, , drop = FALSE], ks[["Obese"]], verbose = FALSE, seed = 1)
    l0 <- log_marg_sample(fitted(f0), mixturewt(f0)$pi, count[i, ])
    l1 <- log_marg_sample(fitted(f1), mixturewt(f1)$pi, count[i, ])
    p1 <- length(tr1) / length(tr)
    plogis((l1 + log(p1)) - (l0 + log(1 - p1)))
  }
  r <- mclapply(idx_lo, function(i) tryCatch(un(i), error = function(e) NA_real_),
                mc.cores = NCORES)
  unlist(r)
}

# 7.2 Forêts aléatoires (article : package randomForest, heuristiques de
# Liaw & Wiener pour mtry et ntree ; ici valeurs par défaut)
prob_rf_cv <- function(groupes, normaliser = TRUE) {
  Xr <- if (normaliser) count / rowSums(count) else count
  un <- function(i) {
    tr <- idx_lo[groupes[idx_lo] != groupes[i]]
    rf <- randomForest(x = Xr[tr, ], y = factor(cls[tr], levels = c("Lean", "Obese")),
                       ntree = 500)
    predict(rf, Xr[i, , drop = FALSE], type = "prob")[, "Obese"]
  }
  unlist(mclapply(idx_lo, un, mc.cores = NCORES))
}

# 7.3 Leave-one-out de l'article : on retire UN échantillon à la fois
g_loo <- rownames(count)
p_dmm_loo <- cached("loo_dmm", prob_dmm_cv(g_loo))
p_rf_loo  <- cached("loo_rf",  prob_rf_cv(g_loo))

resume_cv <- function(p, nom) {
  ok <- !is.na(p); cm <- confusion(p[ok], cls[idx_lo][ok])
  cat("\n==", nom, "==\n"); print(cm)
  cat("Erreur :", round(100 * (1 - sum(diag(cm)) / sum(cm)), 1), "%   AUC :",
      round(auc(p[ok], y01[ok]), 3), "\n")
}
resume_cv(p_rf_loo,  "Forets aleatoires, LOO  (article : erreur 18,5 %, AUC 0,85)")
resume_cv(p_dmm_loo, "DMM generatif, LOO       (article : erreur 22,4 %, AUC 0,79)")
cat("\nClassifieur constant 'Obese' : erreur",
    round(100 * mean(cls[idx_lo] == "Lean"), 1), "%\n")      # 24,0 %

# Figure 5 : courbes ROC
r_rf <- roc_curve(p_rf_loo, y01); r_dmm <- roc_curve(p_dmm_loo[!is.na(p_dmm_loo)], y01[!is.na(p_dmm_loo)])
plot(100 * r_dmm$fpr, 100 * r_dmm$tpr, type = "s", lwd = 2, xlab = "Faux positifs (%)",
     ylab = "Vrais positifs (%)", main = "Figure 5 : courbes ROC (Twins, LOO)")
lines(100 * r_rf$fpr, 100 * r_rf$tpr, type = "s", lwd = 2, lty = 2)
abline(0, 1, col = "grey"); legend("bottomright", c("DMM", "Random forests"), lty = 1:2, lwd = 2)

pdf(file.path(DIR_OUT, "fig_roc.pdf"), width = 6.5, height = 6.5)
par(mar = c(5, 5, 3, 1), cex.lab = 1.5, cex.axis = 1.3)
plot(100 * r_dmm$fpr, 100 * r_dmm$tpr, type = "s", lwd = 3, col = "#0F5C63",
     xlab = "Faux positifs (%)", ylab = "Vrais positifs (%)", main = "")
lines(100 * r_rf$fpr, 100 * r_rf$tpr, type = "s", lwd = 3, lty = 2, col = "#A94F1D")
abline(0, 1, col = "grey")
legend("bottomright", c("DMM", "Forêts aléatoires"), col = c("#0F5C63", "#A94F1D"),
       lty = 1:2, lwd = 3, cex = 1.3, bty = "n")
dev.off()

# 7.4 EXTENSION : validation croisée groupée par individu
# Dans le LOO de l'article, l'autre prélèvement du même individu reste dans
# l'apprentissage, ce qui peut rendre les performances optimistes. Ici on retire
# les deux prélèvements d'un individu. (On ne peut pas retirer les familles,
# l'appartenance familiale n'est pas dans le package.)
p_dmm_grp <- cached("cvgroupe_dmm", prob_dmm_cv(individu))
p_rf_grp  <- cached("cvgroupe_rf",  prob_rf_cv(individu))
resume_cv(p_rf_grp,  "Forets aleatoires, CV groupee par individu")
resume_cv(p_dmm_grp, "DMM generatif, CV groupee par individu")

# Raccourci du package (équivalent, sans extension groupée) :
# xval <- cvdmngroup(nrow(count), count, c(Lean = 1, Obese = 3), pheno, verbose = TRUE)

ok <- !is.na(p_dmm_grp)
g_dmm <- roc_curve(p_dmm_grp[ok], y01[ok]); g_rf <- roc_curve(p_rf_grp, y01)
pdf(file.path(DIR_OUT, "fig_roc_groupe.pdf"), width = 6.5, height = 6.5)
par(mar = c(5, 5, 3, 1), cex.lab = 1.5, cex.axis = 1.3)
plot(100 * r_dmm$fpr, 100 * r_dmm$tpr, type = "s", lwd = 2, col = "#0F5C6355",
     xlab = "Faux positifs (%)", ylab = "Vrais positifs (%)", main = "")
lines(100 * r_rf$fpr, 100 * r_rf$tpr, type = "s", lwd = 2, lty = 2, col = "#A94F1D55")
lines(100 * g_dmm$fpr, 100 * g_dmm$tpr, type = "s", lwd = 3, col = "#0F5C63")
lines(100 * g_rf$fpr, 100 * g_rf$tpr, type = "s", lwd = 3, lty = 2, col = "#A94F1D")
abline(0, 1, col = "grey")
legend("bottomright", c("DMM (groupée)", "Forêts (groupée)", "Leave-one-out (pâle)"),
       col = c("#0F5C63", "#A94F1D", "grey60"), lty = c(1, 2, 1), lwd = 3, cex = 1.1, bty = "n")
dev.off()

round(c(DMM_loo = auc(p_dmm_loo[!is.na(p_dmm_loo)], y01[!is.na(p_dmm_loo)]),
        DMM_groupe = auc(p_dmm_grp[ok], y01[ok]),
        RF_loo = auc(p_rf_loo, y01), RF_groupe = auc(p_rf_grp, y01)), 3)

# ## 8. DONNÉES IBD #############################################################
# # Les données de Willing et al. (2010) ne sont pas dans le package. Fournissez :
# #   ibd_counts : matrice échantillons x genres (comptages)
# #   ibd_pheno  : facteur de niveaux H, CCD, ICD, UC
# # Exemple : ibd_counts <- as.matrix(read.csv("ibd_counts.csv", row.names = 1))
# #           ibd_pheno  <- factor(read.csv("ibd_pheno.csv")$pheno, c("H","CCD","ICD","UC"))
# 
# if (exists("ibd_counts") && exists("ibd_pheno")) {
#   # Une seule composante pour l'ensemble, puis pour chaque phénotype
#   f_all <- dmn(ibd_counts, 1, verbose = FALSE, seed = 1)
#   f_ph  <- lapply(levels(ibd_pheno), function(l)
#     dmn(ibd_counts[ibd_pheno == l, , drop = FALSE], 1, verbose = FALSE, seed = 1))
#   names(f_ph) <- levels(ibd_pheno)
#   theta_ibd <- c(Ensemble = mixturewt(f_all)$theta, sapply(f_ph, function(f) mixturewt(f)$theta))
#   cat("theta (article : 15,7 ; H 22,2 ; CCD 39,4 ; ICD 5,1 ; UC 38,5)\n")
#   print(round(theta_ibd, 1))     # theta petit = communautés plus variables
# 
#   # Table 3 : écart des moyennes de chaque phénotype à la référence
#   m0 <- fitted(f_all, scale = TRUE)[, 1]
#   M  <- sapply(f_ph, function(f) fitted(f, scale = TRUE)[, 1])
#   d_ph <- colSums(abs(M - m0)); print(round(100 * d_ph))      # article : 9, 20, 48, 27 (total 104)
#   d_g <- rowSums(abs(M - m0)); oo <- order(d_g, decreasing = TRUE)
#   print(round(head(data.frame(m0 = 100 * m0[oo], 100 * M[oo, ], Diff = 100 * d_g[oo]), 25), 2))
# 
#   # NMDS coloré par phénotype
#   Ri <- ibd_counts / rowSums(ibd_counts)
#   Di <- bray(Ri) + 1e-8; diag(Di) <- 0
#   ni <- isoMDS(as.dist(Di), k = 2, trace = FALSE)$points
#   plot(ni, col = c("black", "red", "green3", "blue")[as.integer(ibd_pheno)], pch = 19,
#        xlab = "NMDS - axe 1", ylab = "NMDS - axe 2", main = "Figure 6 : IBD")
#   legend("topright", levels(ibd_pheno), col = c("black", "red", "green3", "blue"), pch = 19)
# } else {
#   message("Section 8 ignoree : objets ibd_counts / ibd_pheno non fournis.")
# }


## 9. IMPLÉMENTATION EM ÉCRITE À LA MAIN #####################################
# Mélange de Dirichlet-multinomiales par EM :
#  - étape E : tau_ik proportionnel à pi_k B(alpha_k + X_i) / B(alpha_k)  (éq. 12)
#  - étape M : pi_k = moyenne des tau_ik (éq. 13) ; log(alpha_k) par L-BFGS-B
#    sur le critère pénalisé par l'hyperprior Gamma (gradient analytique).
# Le critère suivi est log p(X|Q) + log-prior : il croît à chaque itération
# (EM généralisé, étape M partielle).

dmm_em <- function(X, K, nu = NU, eta = ETA, maxit = 300, tol = 1e-7,
                   theta0 = 20, seed = 1, verbose = FALSE) {
  set.seed(seed)
  N <- nrow(X); S <- ncol(X)
  prop <- X / rowSums(X)
  # Initialisation : k-means sur sqrt(proportions) (distance de Hellinger)
  cl <- if (K == 1) rep(1L, N) else kmeans(sqrt(prop), centers = K, nstart = 10)$cluster
  tau <- sapply(seq_len(K), function(k) as.numeric(cl == k))
  tau <- matrix(tau, N, K)
  lam <- sapply(seq_len(K), function(k) {
    m <- colSums(X[cl == k, , drop = FALSE]) + 0.5; log(theta0 * m / sum(m))
  })
  lam <- matrix(lam, S, K)
  obj_old <- -Inf
  for (it in seq_len(maxit)) {
    pi <- pmax(colMeans(tau), 1e-8); pi <- pi / sum(pi)          # étape M : pi
    for (k in seq_len(K)) {                                       # étape M : alpha
      o <- optim(lam[, k], negQ, grad_neg, X = X, tau = tau[, k], nu = nu, eta = eta,
                 method = "L-BFGS-B", lower = -25, upper = 12, control = list(maxit = 100))
      lam[, k] <- o$par
    }
    A <- exp(lam)
    r <- resp(X, A, pi); tau <- r$tau                             # étape E
    obj <- r$ll - nu * sum(A) + eta * sum(lam)
    if (verbose) cat(sprintf("iter %3d  critere %.4f\n", it, obj))
    if (abs(obj - obj_old) < tol * (abs(obj_old) + 1)) break
    obj_old <- obj
  }
  list(alpha = A, pi = pi, tau = tau, ll = r$ll, obj = obj, iter = it, K = K)
}

# 9.1 Test sur les données Twins, K = 1..5, comparé au package
fits_own <- cached("fits_own_twins", lapply(1:5, function(k) dmm_em(count, k)))
lap_own  <- sapply(fits_own, function(f) laplace_own(count, f))
cat("Laplace maison K=1..5 :", round(lap_own), "\n")
cat("Laplace package K=1..5 :", round(lplc[1:5]), "\n")
cat("K optimal (maison) :", which.min(lap_own), "\n")
# Les valeurs absolues peuvent différer (hyperparamètres, coefficient
# multinomial, détails de la hessienne) : comparer surtout l'allure en K et les
# écarts entre K. Avec coef = TRUE on ajoute le coefficient multinomial :
lap_own_coef <- sapply(fits_own, function(f) laplace_own(count, f, coef = TRUE))
cat("Laplace maison avec coefficient multinomial :", round(lap_own_coef), "\n")

# 9.2 Les partitions coïncident-elles ?
e_own <- max.col(fits_own[[4]]$tau)
print(table(package = e, maison = e_own))


## 10. SIMULATION : DMM VS K-MEANS ############################################
# Données simulées d'un mélange de 3 Dirichlet-multinomiales, de dispersions
# différentes et de profondeurs très inégales. On compare la partition retrouvée
# par le DMM (EM maison) et celle du k-means sur sqrt(proportions).

simule_dmm <- function(N = 300, S = 40, K = 3, pi = c(.4, .35, .25), theta = c(80, 40, 15)) {
  base <- matrix(rexp(S * K)^2, S, K); base <- sweep(base, 2, colSums(base), "/")
  z <- sample(K, N, TRUE, prob = pi)
  Jv <- round(exp(rnorm(N, log(1500), 0.9)))                       # profondeurs inégales
  X <- t(sapply(seq_len(N), function(i) {
    g <- rgamma(S, shape = theta[z[i]] * base[, z[i]] + 1e-3)      # tirage Dirichlet
    p <- g / sum(g); rmultinom(1, Jv[i], p)[, 1]
  }))
  list(X = X, z = z)
}
purete <- function(z, cl) sum(apply(table(z, cl), 1, max)) / length(z)

set.seed(11)
sim <- simule_dmm()
fits_sim <- lapply(1:5, function(k) dmm_em(sim$X, k, seed = 3))
lap_sim <- sapply(fits_sim, function(f) laplace_own(sim$X, f))
bic_sim <- sapply(fits_sim, function(f) {
  M <- f$K * ncol(sim$X) + f$K - 1; -2 * f$ll + M * log(nrow(sim$X)) })
cat("Simulation - K optimal : Laplace", which.min(lap_sim), " BIC", which.min(bic_sim),
    " (vrai K = 3)\n")
cl_dmm <- max.col(fits_sim[[3]]$tau)
cl_km  <- kmeans(sqrt(sim$X / rowSums(sim$X)), centers = 3, nstart = 20)$cluster
cat("Purete DMM :", round(purete(sim$z, cl_dmm), 3),
    " k-means :", round(purete(sim$z, cl_km), 3), "\n")
# Pistes : faire varier la dispersion des profondeurs, répéter sur 100 jeux et
# moyenner, examiner la sensibilité à l'initialisation, comparer à BIC / ICL.


## 11. RÉCAPITULATIF COMPARÉ À L'ARTICLE ######################################
rec <- data.frame(
  quantite = c("K optimal (Twins)", "Ecart Laplace K=3 / K=4", "Laplace K=4 (package)",
               "Erreur RF, LOO (%)", "Erreur DMM, LOO (%)", "AUC RF, LOO", "AUC DMM, LOO"),
  article  = c(4, 41, NA, 18.5, 22.4, 0.85, 0.79),
  obtenu   = c(K_best, round(lplc[3] - lplc[4]), round(lplc[4]),
               round(100 * mean((p_rf_loo >= .5) != y01), 1),
               round(100 * mean((p_dmm_loo >= .5) != y01, na.rm = TRUE), 1),
               round(auc(p_rf_loo, y01), 3),
               round(auc(p_dmm_loo[!is.na(p_dmm_loo)], y01[!is.na(p_dmm_loo)]), 3)))
print(rec, row.names = FALSE)
write.csv(rec, file.path(DIR_OUT, "recapitulatif.csv"), row.names = FALSE)

dev.off()
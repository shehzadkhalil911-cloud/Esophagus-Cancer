## Prognostic analysis of cuproptosis genes/axes in GSE53625 tumours (n = 179)
suppressMessages(library(survival)); OUT <- "output"
L <- readRDS(file.path(OUT, "GSE53625_symbol_expr.rds")); e <- L$e2; m <- L$m2
core21 <- c("FDX1","LIAS","LIPT1","DLD","DLAT","PDHA1","PDHB","DLST","MTF1","GLS","CDKN2A","SLC31A1","ATP7A","ATP7B","DBT","GCSH","HSPB1","HSPA9","NLRP3","NFE2L2","SLC31A2")
pro7 <- c("FDX1","LIAS","LIPT1","DLD","DLAT","PDHA1","PDHB"); anti3 <- c("MTF1","GLS","CDKN2A")
t <- m$group == "Tumor"; et <- e[, t]; mt <- m[t, ]
cl <- data.frame(time = as.numeric(mt$survival.time.months.), event = as.integer(mt$death.at.fu == "yes"),
                 age = as.numeric(mt$age), sex = factor(mt$Sex), stage = factor(mt$tnm.stage, levels = c("I","II","III")),
                 grade = factor(mt$tumor.grade), adjuvant = factor(mt$adjuvant.therapy))
cat("n =", nrow(cl), " events =", sum(cl$event), " median follow-up (reverse KM) =",
    round(summary(survfit(Surv(time, 1 - event) ~ 1, cl))$table["median"], 1), "months\n")
print(table(cl$stage, useNA = "a")); print(table(cl$grade, useNA = "a"))
z <- function(x) as.numeric(scale(x))
zs <- t(scale(t(et[intersect(core21, rownames(et)), ])))
cl$pro7 <- z(colMeans(zs[pro7, ])); cl$anti3 <- z(colMeans(zs[anti3, ])); cl$balance <- z(cl$pro7 - cl$anti3)
cox1 <- function(v, adj = FALSE) {
  f <- if (adj) as.formula(paste("Surv(time,event) ~", v, "+ age + sex + stage")) else as.formula(paste("Surv(time,event) ~", v))
  fit <- coxph(f, data = cl); s <- summary(fit)$coefficients[v, ]; ci <- summary(fit)$conf.int[v, ]
  ph <- tryCatch(cox.zph(fit)$table[v, "p"], error = function(e) NA)
  data.frame(variable = v, adjusted = adj, HR = ci["exp(coef)"], lower95 = ci["lower .95"], upper95 = ci["upper .95"], p = s["Pr(>|z|)"], PH_test_p = ph)
}
for (g in rownames(zs)) cl[[paste0("g_", g)]] <- zs[g, ]
vars <- c("pro7", "anti3", "balance", paste0("g_", rownames(zs)))
res <- rbind(do.call(rbind, lapply(vars, cox1, adj = FALSE)), do.call(rbind, lapply(vars, cox1, adj = TRUE)))
res$variable <- sub("^g_", "", res$variable)
res$FDR_within_genes <- NA
for (a in c(FALSE, TRUE)) { i <- res$adjusted == a & !(res$variable %in% c("pro7","anti3","balance")); res$FDR_within_genes[i] <- p.adjust(res$p[i], "BH") }
rownames(res) <- NULL; print(res, digits = 3)
write.csv(res, file.path(OUT, "survival_cox_GSE53625.csv"), row.names = FALSE)
## clinical model alone, for reference
print(summary(coxph(Surv(time, event) ~ age + sex + stage, cl))$coefficients)
## KM: median split of pro7 axis
cl$pro7_grp <- factor(ifelse(cl$pro7 > median(cl$pro7), "High", "Low"), levels = c("Low", "High"))
lr <- survdiff(Surv(time, event) ~ pro7_grp, cl); cat("log-rank p (pro7 median split) =", 1 - pchisq(lr$chisq, 1), "\n")
saveRDS(cl, file.path(OUT, "survival_clinical.rds"))
## association of axes with stage (tumours)
print(kruskal.test(pro7 ~ stage, cl)); print(kruskal.test(anti3 ~ stage, cl))

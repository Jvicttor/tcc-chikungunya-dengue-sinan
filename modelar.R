# =========================================================
# Modelagem - diagnóstico diferencial (SINAN)
#
#   Alvos (gerados pelo preparar_base_modelo.R):
#     dengue_chik     : 1 = chikungunya (13) ; 0 = dengue (10/11/12)
#     chik_descartado : 1 = chikungunya (13) ; 0 = suspeita descartada (5)
#
#   Treino ...... 2024 (80%; com amostra da classe 0 quando ela é muito grande)
#   Validação ... 2024 (20%, distribuição real) -> nº de árvores e limiar
#   Teste ....... 2025 inteiro
#
#   Variantes:
#     todos       : todos os casos confirmados (laboratório + clínico-epidemiológico)
#     laboratorio : só casos confirmados/descartados em laboratório (CRITERIO = 1),
#                   para checar se o modelo não está só reaprendendo o critério clínico
#     sem_uf      : todos os casos, sem a UF (quanto do desempenho vem da geografia)
#
#   Modelos  : regressão logística e XGBoost
#   Saídas   : resultados/<alvo>/  (métricas, odds ratios, importância, gráficos)
#
# Requer: install.packages(c("data.table", "xgboost"))
# =========================================================

# ---------------- CONFIGURAÇÃO ----------------
PASTA       <- "C:/Projetos/tcc"
ALVOS       <- c("dengue_chik", "chik_descartado")
ANO_TREINO  <- 2024
ANO_TESTE   <- 2025
FRACAO_VAL  <- 0.20
# fração da classe 0 mantida no treino (1 = sem amostragem)
FRACAO_NEG  <- c(dengue_chik = 0.20, chik_descartado = 1)
RECALL_ALVO <- 0.80
N_ARVORES   <- 1000
USAR_UF     <- TRUE
VARIANTES   <- c("todos", "laboratorio", "sem_uf")   # sem_uf = todos os casos, sem a UF entre as variáveis
VAR_GRAF    <- c("todos", "laboratorio")             # variantes desenhadas nos gráficos
SEMENTE     <- 42
# ----------------------------------------------

for (p in c("data.table", "xgboost", "Matrix"))
  if (!requireNamespace(p, quietly = TRUE)) stop("Instale o pacote: install.packages('", p, "')")
library(data.table)
library(Matrix)
library(splines)
setwd(PASTA)
t0 <- Sys.time()
passo <- function(...) message(sprintf("[%4.1f min] ", as.numeric(difftime(Sys.time(), t0, units = "mins"))), ...)

UFS <- c("AC","AL","AM","AP","BA","CE","DF","ES","GO","MA","MG","MS","MT","PA","PB",
         "PE","PI","PR","RJ","RN","RO","RR","RS","SC","SE","SP","TO")
sintomas <- c("febre","mialgia","cefaleia","exantema","vomito","nausea","dor_costas",
              "conjuntvit","artrite","artralgia","petequia_n","leucopenia","laco","dor_retro")
comorb   <- c("diabetes","hematolog","hepatopat","renal","hipertensa","acido_pept","auto_imune")
MODELOS  <- c("XGBoost", "Logistica")
ROT_M    <- c(XGBoost = "XGBoost", Logistica = "Logística")
ROT_V    <- c(todos = "todos os casos", laboratorio = "só laboratório", sem_uf = "sem UF")
DESC_ALVO <- c(dengue_chik = "chikungunya (vs dengue)", chik_descartado = "chikungunya (vs descartado)")
POS_ALVO  <- c(dengue_chik = "chikungunya", chik_descartado = "chikungunya")

# ---------- funções ----------
ler <- function(alvo, ano) {
  arq <- sprintf("dados/modelo/base_modelo_%d_%s.rds", ano, alvo)
  if (!file.exists(arq)) stop("Não achei ", arq, ". Rode antes o preparar_base_modelo.R")
  b <- as.data.table(readRDS(arq))
  for (v in c(sintomas, comorb, "outras_comorbidades"))
    set(b, i = which(is.na(b[[v]])), j = v, value = 0L)
  b[is.na(uf_resid) | !uf_resid %in% UFS, uf_resid := "SP"]
  b[, sexo   := factor(fcase(sexo_fem == 1L, "F", sexo_fem == 0L, "M", default = "Ignorado"),
                       levels = c("F", "M", "Ignorado"))]
  b[, gest   := factor(fcase(gestante == 1L, "Sim", gestante == 0L, "Nao", default = "Ignorado"),
                       levels = c("Nao", "Sim", "Ignorado"))]
  b[, raca   := factor(raca, levels = c("Branca","Parda","Preta","Amarela","Indigena","Ignorado"))]
  b[, uf     := relevel(factor(uf_resid, levels = UFS), ref = "SP")]
  b[, mes    := factor(mes_sintomas, levels = 1:12)]
  b[, atraso := pmin(pmax(atraso_notif, 0L), 60L)]
  b
}
auc_roc <- function(y, p) {
  r <- rank(p); n1 <- as.numeric(sum(y == 1)); n0 <- as.numeric(sum(y == 0))
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
auc_pr <- function(y, p) {
  o <- order(p, decreasing = TRUE); y <- y[o]
  sum((cumsum(y) / seq_along(y))[y == 1]) / sum(y)
}
limiar_recall <- function(y, p, rec) sort(p[y == 1], decreasing = TRUE)[ceiling(rec * sum(y == 1))]
captura <- function(y, p, frac) {
  n <- ceiling(frac * length(y)); o <- order(p, decreasing = TRUE)
  sum(y[o][seq_len(n)]) / sum(y)
}
avaliar <- function(y, p, lim) {
  pred <- as.integer(p >= lim)
  tp <- sum(pred == 1 & y == 1); fp <- sum(pred == 1 & y == 0)
  fn <- sum(pred == 0 & y == 1); tn <- sum(pred == 0 & y == 0)
  data.table(n = length(y), prevalencia = round(mean(y), 4),
             auc_roc = round(auc_roc(y, p), 4), auc_pr = round(auc_pr(y, p), 4),
             captura_top10 = round(captura(y, p, 0.10), 4),
             limiar = signif(lim, 4), recall = round(tp / (tp + fn), 4),
             especificidade = round(tn / (tn + fp), 4), precisao = round(tp / (tp + fp), 4),
             pct_sinalizados = round(mean(pred), 4), vp = tp, fp = fp, fn = fn, vn = tn)
}
nome_eval <- if ("evals" %in% names(formals(xgboost::xgb.train))) "evals" else "watchlist"

ajustar <- function(tr, conjuntos, rotulo, usar_uf) {
  termo_uf <- if (usar_uf) "uf +" else ""
  out <- list(pred = list(), lim = list())
  f_glm <- as.formula(paste(
    "alvo ~ ns(idade_anos, df = 4) + sexo + gest + raca +", termo_uf, "mes + atraso +",
    paste(sintomas, collapse = " + "), "+ diabetes + hipertensa + outras_comorbidades"))
  passo("[", rotulo, "] Regressão logística ...")
  m_log <- glm(f_glm, data = tr, family = binomial(), model = FALSE)
  out$pred[["Logistica"]] <- lapply(conjuntos, function(d)
    as.numeric(predict(m_log, newdata = d, type = "response")))
  co <- summary(m_log)$coefficients
  out$or <- data.table(termo = rownames(co),
                       odds_ratio = round(exp(co[, 1]), 3),
                       ic95_inf   = round(exp(co[, 1] - 1.96 * co[, 2]), 3),
                       ic95_sup   = round(exp(co[, 1] + 1.96 * co[, 2]), 3),
                       p_valor    = signif(co[, 4], 3))[termo != "(Intercept)" & !grepl("^ns\\(", termo)]
  rm(m_log); invisible(gc())

  f_xgb <- as.formula(paste(
    "~ idade_anos + sexo + gest + raca +", termo_uf, "mes + atraso + n_sintomas + n_comorbidades +",
    paste(c(sintomas, comorb), collapse = " + ")))
  matriz <- function(d) {
    X <- sparse.model.matrix(f_xgb, data = d)
    stopifnot(nrow(X) == nrow(d))
    X[, colnames(X) != "(Intercept)", drop = FALSE]
  }
  X_tr <- matriz(tr)
  d_tr <- xgboost::xgb.DMatrix(X_tr, label = tr$alvo)
  d_cj <- lapply(conjuntos, function(d) xgboost::xgb.DMatrix(matriz(d), label = d$alvo))
  params <- list(objective = "binary:logistic", eval_metric = "aucpr",
                 eta = 0.1, max_depth = 6, min_child_weight = 5,
                 subsample = 0.8, colsample_bytree = 0.8,
                 scale_pos_weight = sum(tr$alvo == 0) / sum(tr$alvo == 1),
                 nthread = max(1L, parallel::detectCores() - 1L))
  treinar <- function(nrounds, com_val) {
    args <- list(params = params, data = d_tr, nrounds = nrounds, verbose = 0)
    if (com_val) args[[nome_eval]] <- list(validacao = d_cj[[1]])
    do.call(xgboost::xgb.train, args)
  }
  passo("[", rotulo, "] XGBoost: buscando o nº de árvores ...")
  m_busca <- treinar(N_ARVORES, TRUE)
  log_ev  <- as.data.table(if (!is.null(m_busca$evaluation_log)) m_busca$evaluation_log
                           else attributes(m_busca)$evaluation_log)
  out$melhor <- which.max(log_ev[[ncol(log_ev)]])
  out$log_ev <- log_ev
  rm(m_busca); invisible(gc())
  passo("[", rotulo, "] XGBoost final com ", out$melhor, " árvores ...")
  m_xgb <- treinar(out$melhor, FALSE)
  out$pred[["XGBoost"]] <- lapply(d_cj, function(d) as.numeric(predict(m_xgb, d)))
  out$imp <- as.data.table(xgboost::xgb.importance(model = m_xgb, feature_names = colnames(X_tr)))
  out$modelo_xgb <- m_xgb
  rm(d_tr, d_cj, X_tr); invisible(gc())
  for (m in MODELOS) out$lim[[m]] <- limiar_recall(conjuntos[[1]]$alvo, out$pred[[m]][[1]], RECALL_ALVO)
  out
}

# ---------- gráficos ----------
COR  <- c(XGBoost = "#257de0", Logistica = "#f47230")   # par validado para daltonismo
TXT  <- "#191919"; TXT2 <- "#666666"; GRADE <- "#e6e6e6"; CINZA <- "#c4c4c4"
LTY  <- c(todos = 1, laboratorio = 2)
fmt  <- function(x, d = 1) formatC(x, format = "f", digits = d, decimal.mark = ",")
ROTULOS <- c(leucopenia = "Leucopenia", atraso = "Atraso de notificação", idade_anos = "Idade",
             vomito = "Vômito", nausea = "Náusea", n_comorbidades = "Nº de comorbidades",
             n_sintomas = "Nº de sintomas", dor_costas = "Dor nas costas", cefaleia = "Cefaleia",
             artralgia = "Artralgia intensa", artrite = "Artrite", petequia_n = "Petéquias",
             febre = "Febre", mialgia = "Mialgia", exantema = "Exantema", conjuntvit = "Conjuntivite",
             laco = "Prova do laço positiva", dor_retro = "Dor retro-orbital", diabetes = "Diabetes",
             hipertensa = "Hipertensão", outras_comorbidades = "Outras comorbidades",
             hematolog = "Doença hematológica", hepatopat = "Hepatopatia", renal = "Doença renal",
             acido_pept = "Doença ácido-péptica", auto_imune = "Doença autoimune",
             gestSim = "Gestante", gestIgnorado = "Gestação ignorada", sexoM = "Sexo masculino",
             sexoIgnorado = "Sexo ignorado")
rotulo <- function(x) {
  r <- unname(ROTULOS[x])
  r <- ifelse(is.na(r) & grepl("^uf", x),   paste("UF:", sub("^uf", "", x)), r)
  r <- ifelse(is.na(r) & grepl("^raca", x), paste("Raça/cor:", tolower(sub("^raca", "", x))), r)
  r <- ifelse(is.na(r) & grepl("^mes", x),  paste("Mês", sub("^mes", "", x)), r)
  ifelse(is.na(r), x, r)
}
estilo <- function() par(mar = c(4.5, 4.5, 4.5, 1.5), col.axis = TXT2, col.lab = TXT, fg = TXT2,
                         las = 1, cex.axis = 0.85, tcl = -0.25, mgp = c(2.8, 0.6, 0))
titulo <- function(t, s) {
  title(main = t, adj = 0, line = 2.2, cex.main = 1.0, col.main = TXT, font.main = 2)
  mtext(s, side = 3, adj = 0, line = 0.8, cex = 0.78, col = TXT2)
}
eixo_pct <- function(lado, at) axis(lado, at = at, labels = paste0(round(100 * at), "%"))
curva <- function(y, p, n_pts = 600) {
  o <- order(p, decreasing = TRUE); y <- y[o]; k <- seq_along(y); tp <- cumsum(y)
  idx <- unique(round(seq(min(200, length(y)), length(y), length.out = n_pts)))
  data.table(frac = k[idx] / length(y), recall = tp[idx] / sum(y), precisao = tp[idx] / k[idx])
}

# =========================================================
for (ALVO in ALVOS) {
  message("\n==================== ", ALVO, " ====================")
  set.seed(SEMENTE)
  DIR <- file.path("resultados", ALVO)
  dir.create(file.path(DIR, "graficos"), recursive = TRUE, showWarnings = FALSE)

  base_tr <- ler(ALVO, ANO_TREINO)
  te_all  <- ler(ALVO, ANO_TESTE)
  idx_val <- base_tr[, .I[runif(.N) < FRACAO_VAL], by = alvo]$V1
  val_all <- base_tr[idx_val]
  tr_all  <- base_tr[-idx_val]
  rm(base_tr); invisible(gc())
  TESTE <- paste("Teste", ANO_TESTE)

  res <- list()
  for (v in VARIANTES) {
    filtro <- function(d) if (v == "laboratorio") d[criterio_lab == 1L] else d
    tr <- filtro(tr_all)
    tr <- tr[alvo == 1L | runif(.N) < FRACAO_NEG[[ALVO]]]
    conj <- list(filtro(val_all), filtro(te_all))
    names(conj) <- c(paste("Validação", ANO_TREINO), TESTE)
    if (v == "todos") conj[[paste(TESTE, "- só laboratório")]] <- te_all[criterio_lab == 1L]
    passo(sprintf("[%s] treino %s linhas (%.1f%% positivos); %s", v, format(nrow(tr), big.mark = "."),
                  100 * mean(tr$alvo),
                  paste(sprintf("%s: %s (%.1f%%)", names(conj), format(sapply(conj, nrow), big.mark = "."),
                                100 * sapply(conj, function(d) mean(d$alvo))), collapse = " | ")))
    r <- ajustar(tr, conj, paste(ALVO, v), usar_uf = USAR_UF && v != "sem_uf")
    r$y <- lapply(conj, function(d) d$alvo)
    r$n_tr <- nrow(tr); r$prev_tr <- mean(tr$alvo)
    res[[v]] <- r
    rm(tr, conj); invisible(gc())
  }
  rm(tr_all, val_all, te_all); invisible(gc())

  # ---------- tabelas ----------
  metricas <- rbindlist(lapply(VARIANTES, function(v) rbindlist(lapply(MODELOS, function(m)
    rbindlist(lapply(names(res[[v]]$y), function(cj)
      cbind(data.table(variante = v, modelo = ROT_M[[m]], conjunto = cj),
            avaliar(res[[v]]$y[[cj]], res[[v]]$pred[[m]][[cj]], res[[v]]$lim[[m]]))))))))
  fwrite(metricas, file.path(DIR, "metricas.csv"))
  for (v in VARIANTES) {
    fwrite(res[[v]]$or[order(-odds_ratio)], file.path(DIR, sprintf("odds_ratios_logistica_%s.csv", v)))
    fwrite(res[[v]]$imp, file.path(DIR, sprintf("importancia_xgboost_%s.csv", v)))
    fwrite(res[[v]]$log_ev, file.path(DIR, sprintf("xgboost_curva_validacao_%s.csv", v)))
    xgboost::xgb.save(res[[v]]$modelo_xgb, file.path(DIR, sprintf("modelo_xgboost_%s.json", v)))
  }

  # ---------- gráficos ----------
  curvas <- rbindlist(lapply(VAR_GRAF, function(v) rbindlist(lapply(MODELOS, function(m)
    cbind(data.table(variante = v, modelo = m), curva(res[[v]]$y[[TESTE]], res[[v]]$pred[[m]][[TESTE]]))))))
  prev <- mean(res$todos$y[[TESTE]])
  aux  <- metricas[conjunto == TESTE & variante == "todos"]
  ap_x <- aux[modelo == "XGBoost", auc_pr]
  roc_x <- aux[modelo == "XGBoost", auc_roc]
  legenda <- function(pos) {
    vv <- rep(VAR_GRAF, times = length(MODELOS)); mm <- rep(MODELOS, each = length(VAR_GRAF))
    legend(pos, bty = "n", cex = 0.78, text.col = TXT, seg.len = 2.5,
           legend = c(paste(ROT_M[mm], "-", ROT_V[vv]), "Modelo aleatório (todos os casos)"),
           col = c(COR[mm], TXT2), lty = c(LTY[vv], 3), lwd = c(rep(2, length(vv)), 1.5))
  }
  sub_teste <- sprintf("%s, %s; tracejado = só casos de laboratório",
                       DESC_ALVO[[ALVO]], tolower(TESTE))

  # PR
  png(file.path(DIR, "graficos", "curva_precisao_recall.png"), width = 1800, height = 1200, res = 220)
  estilo()
  ymax <- min(1, max(curvas[recall > 0.02, precisao]) * 1.05)
  yt <- pretty(c(0, ymax)); yt <- yt[yt <= 1]
  plot(NA, xlim = c(0, 1), ylim = c(0, max(ymax, max(yt))), xaxt = "n", yaxt = "n",
       xlab = sprintf("Recall (%% dos casos de %s detectados)", POS_ALVO[[ALVO]]),
       ylab = "Precisão (% de acertos entre os sinalizados)")
  eixo_pct(1, seq(0, 1, 0.2)); eixo_pct(2, yt)
  abline(h = yt, v = seq(0, 1, 0.2), col = GRADE, lwd = 0.8)
  abline(h = prev, col = TXT2, lty = 3, lwd = 1.5)
  for (v in VAR_GRAF) for (m in MODELOS) with(curvas[variante == v & modelo == m],
    lines(recall, precisao, col = COR[[m]], lty = LTY[[v]], lwd = 2))
  titulo(sprintf("XGBoost: AUC-PR %s (aleatório = %s) e AUC-ROC %s", fmt(ap_x, 3), fmt(prev, 3), fmt(roc_x, 3)),
         sub_teste)
  legenda(if (prev > 0.3) "bottomleft" else "topright")
  dev.off()

  # captura
  c10 <- aux[modelo == "XGBoost", captura_top10]
  png(file.path(DIR, "graficos", "captura_por_faixa_de_risco.png"), width = 1800, height = 1200, res = 220)
  estilo()
  plot(NA, xlim = c(0, 1), ylim = c(0, 1), xaxt = "n", yaxt = "n",
       xlab = "% dos pacientes sinalizados (do maior escore para o menor)",
       ylab = sprintf("%% dos casos de %s capturados", POS_ALVO[[ALVO]]))
  eixo_pct(1, seq(0, 1, 0.2)); eixo_pct(2, seq(0, 1, 0.2))
  abline(h = seq(0, 1, 0.2), v = seq(0, 1, 0.2), col = GRADE, lwd = 0.8)
  abline(0, 1, col = TXT2, lty = 3, lwd = 1.5)
  for (v in VAR_GRAF) for (m in MODELOS) with(curvas[variante == v & modelo == m],
    lines(c(0, frac), c(0, recall), col = COR[[m]], lty = LTY[[v]], lwd = 2))
  points(0.10, c10, pch = 21, bg = COR[["XGBoost"]], col = "white", cex = 1.4, lwd = 1.5)
  segments(0.10, c10, 0.44, 0.32, col = TXT2, lwd = 0.8)
  text(0.45, 0.32, sprintf("XGBoost: os 10%% de maior escore\ncapturam %.0f%% dos casos de %s",
                           100 * c10, POS_ALVO[[ALVO]]), adj = c(0, 0.5), cex = 0.78, col = TXT)
  titulo(sprintf("Os 10%% de maior escore concentram %.0f%% dos casos de %s", 100 * c10, POS_ALVO[[ALVO]]),
         paste0(sub_teste, "; diagonal = acaso"))
  legenda("bottomright")
  dev.off()

  # importância
  imp15 <- head(res$todos$imp[order(-Gain)], 15)
  top2  <- imp15$Feature[1:2]
  png(file.path(DIR, "graficos", "importancia_xgboost.png"), width = 1800, height = 1300, res = 220)
  par(mar = c(2, 11, 4.5, 3), col.axis = TXT, fg = TXT2, las = 1, cex.axis = 0.85, tcl = -0.25, mgp = c(2.5, 0.6, 0))
  bp <- barplot(rev(imp15$Gain), horiz = TRUE, names.arg = rotulo(rev(imp15$Feature)),
                col = ifelse(rev(imp15$Feature) %in% top2, COR[["XGBoost"]], CINZA),
                border = NA, space = 0.35, xlim = c(0, max(imp15$Gain) * 1.18), xaxt = "n")
  text(rev(imp15$Gain), bp, paste0(fmt(100 * rev(imp15$Gain)), "%"), pos = 4, cex = 0.75, col = TXT)
  titulo(sprintf("%s e %s somam %s%% do ganho do modelo", rotulo(top2[1]), rotulo(top2[2]),
                 fmt(100 * sum(imp15$Gain[1:2]), 0)),
         sprintf("15 principais variáveis do XGBoost (ganho) - %s, todos os casos", DESC_ALVO[[ALVO]]))
  dev.off()

  # odds ratios clínicos
  clin <- c(sintomas, "gestSim", "diabetes", "hipertensa", "outras_comorbidades")
  orc  <- res$todos$or[termo %in% clin][order(odds_ratio)]
  topo <- orc[which.max(abs(log(odds_ratio)))]
  png(file.path(DIR, "graficos", "odds_ratios_clinicos.png"), width = 1800, height = 1400, res = 220)
  par(mar = c(4.5, 11, 4.5, 3), col.axis = TXT2, col.lab = TXT, fg = TXT2, las = 1, cex.axis = 0.85,
      tcl = -0.25, mgp = c(2.8, 0.6, 0))
  yy <- seq_len(nrow(orc))
  xr <- c(min(orc$ic95_inf) * 0.7, max(orc$ic95_sup) * 1.5)
  plot(NA, log = "x", xlim = xr, ylim = c(0.5, nrow(orc) + 0.5), yaxt = "n", xaxt = "n",
       xlab = "Odds ratio (escala log; IC 95%)", ylab = "")
  xt <- c(0.1, 0.25, 0.5, 1, 2, 4, 8, 16, 32); xt <- xt[xt >= xr[1] & xt <= xr[2]]
  axis(1, at = xt, labels = fmt(xt, 2))
  abline(v = xt, col = GRADE, lwd = 0.8); abline(v = 1, col = TXT2, lwd = 1.2)
  axis(2, at = yy, labels = rotulo(orc$termo), cex.axis = 0.8, col.axis = TXT)
  segments(orc$ic95_inf, yy, orc$ic95_sup, yy, col = TXT2, lwd = 1.5)
  sobe <- orc$ic95_inf > 1; desce <- orc$ic95_sup < 1
  points(orc$odds_ratio, yy, pch = 21, cex = 1.2, lwd = 1.5, col = "white",
         bg = ifelse(sobe, COR[["XGBoost"]], ifelse(desce, TXT2, CINZA)))
  text(ifelse(orc$odds_ratio >= 1, orc$ic95_sup, orc$ic95_inf), yy, fmt(orc$odds_ratio, 2),
       pos = ifelse(orc$odds_ratio >= 1, 4, 2), cex = 0.72, col = TXT)
  titulo(sprintf("%s: odds ratio de %s para %s", rotulo(topo$termo), fmt(topo$odds_ratio, 2), DESC_ALVO[[ALVO]]),
         "Logística, todos os casos. Azul: aumenta a chance; cinza escuro: reduz; claro: IC 95% inclui 1")
  dev.off()

  # ---------- resumo ----------
  resumo <- c(
    sprintf("Modelagem - %s", DESC_ALVO[[ALVO]]),
    paste(sprintf("Treino (%s): %s linhas, %.1f%% positivos", ROT_V[VARIANTES],
                  format(sapply(res, `[[`, "n_tr"), big.mark = "."), 100 * sapply(res, `[[`, "prev_tr")),
          collapse = " | "),
    sprintf("Limiar escolhido na validação para recall de %.0f%%", 100 * RECALL_ALVO),
    paste0("XGBoost - nº de árvores: ",
           paste(sprintf("%s = %d", VARIANTES, sapply(res, function(r) r$melhor)), collapse = ", ")),
    "",
    "Métricas (AUC-PR deve ser comparada com a prevalência = valor de um modelo aleatório):",
    capture.output(print(metricas[, .(variante, modelo, conjunto, prevalencia, auc_roc, auc_pr,
                                      captura_top10, recall, especificidade, precisao, pct_sinalizados)],
                         row.names = FALSE)),
    "",
    "Top 15 variáveis do XGBoost (todos os casos):",
    capture.output(print(imp15[, .(Feature, Gain = round(Gain, 4))], row.names = FALSE)),
    "",
    "Top 15 variáveis do XGBoost (sem UF):",
    capture.output(print(head(res$sem_uf$imp[order(-Gain), .(Feature, Gain = round(Gain, 4))], 15),
                         row.names = FALSE)),
    "",
    "Top 15 variáveis do XGBoost (só laboratório):",
    capture.output(print(head(res$laboratorio$imp[order(-Gain), .(Feature, Gain = round(Gain, 4))], 15),
                         row.names = FALSE)),
    "",
    "Odds ratios clínicos (logística, todos os casos):",
    capture.output(print(orc[order(-odds_ratio)], row.names = FALSE)),
    "",
    "Odds ratios clínicos (logística, só laboratório):",
    capture.output(print(res$laboratorio$or[termo %in% clin][order(-odds_ratio)], row.names = FALSE)),
    "",
    sprintf("Tempo acumulado: %.1f min", as.numeric(difftime(Sys.time(), t0, units = "mins")))
  )
  writeLines(resumo, file.path(DIR, "resumo_modelagem.txt"))
  cat(resumo, sep = "\n")
  rm(res, metricas, curvas); invisible(gc())
}

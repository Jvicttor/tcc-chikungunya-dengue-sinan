# =========================================================
# Download e conversão - SINAN Chikungunya
#   1. Baixa CHIKBRaa.dbc do FTP do DATASUS (dados finais; se não houver, preliminares)
#   2. Converte .dbc -> .dbf -> .csv (lendo em blocos, sem estourar a memória)
#   3. Gera um resumo com a distribuição de CLASSI_FIN e CRITERIO
#
# A chikungunya usa a mesma ficha (e o mesmo dicionário) da dengue no Sinan Online:
#   CLASSI_FIN 13 = chikungunya confirmada ; 5 = descartado ; 8 = inconclusivo
#
# Requer: read.dbc (remotes::install_github("danicat/read.dbc"); não está mais no CRAN)
#         ou microdatasus com read.dbc interno (o script detecta sozinho)
#         data.table (opcional, deixa a gravação do CSV bem mais rápida)
# =========================================================

# ---------------- CONFIGURAÇÃO ----------------
PASTA     <- "C:/Projetos/tcc"
ANOS      <- c(2024, 2025)
TAM_BLOCO <- 50000    # registros por bloco; diminua se faltar memória
# ----------------------------------------------

options(timeout = 7200)
setwd(PASTA)
DIR <- "dados/sinan_chik"
dir.create(DIR, recursive = TRUE, showWarnings = FALSE)
FTP <- "ftp://ftp.datasus.gov.br/dissemin/publicos/SINAN/DADOS"
# Quem converte o .dbc: o pacote read.dbc ou, se ele não estiver instalado,
# a cópia interna que algumas versões do microdatasus trazem.
if (requireNamespace("read.dbc", quietly = TRUE)) {
  CONVERSOR <- "read.dbc"
} else if (requireNamespace("microdatasus", quietly = TRUE) &&
           exists("read.dbc", envir = asNamespace("microdatasus"), inherits = FALSE)) {
  CONVERSOR <- "microdatasus"
} else {
  stop("Nem o read.dbc nem o microdatasus (com read.dbc interno) estão disponíveis nesta versão do R (",
       R.version$major, ".", R.version$minor, "). Pacotes ficam em: ", paste(.libPaths(), collapse = " ; "))
}
message(">> Conversão .dbc via ", CONVERSOR)

baixar <- function(url, destino) {
  ok <- tryCatch({
    download.file(url, destino, mode = "wb", quiet = FALSE)
    file.exists(destino) && file.size(destino) > 0
  }, error = function(e) FALSE, warning = function(w) FALSE)
  if (!ok && file.exists(destino)) file.remove(destino)
  ok
}

tem_dt <- requireNamespace("data.table", quietly = TRUE)
gravar <- function(df, arq) {
  primeiro <- !file.exists(arq)
  if (tem_dt) data.table::fwrite(df, arq, append = !primeiro, col.names = primeiro)
  else write.table(df, arq, sep = ",", row.names = FALSE, col.names = primeiro,
                   append = !primeiro, na = "", fileEncoding = "UTF-8")
}

for (ANO in ANOS) {
  message("\n==================== Chikungunya ", ANO, " ====================")

  # ---------- 1. Download ----------
  nome    <- sprintf("CHIKBR%02d.dbc", ANO %% 100)
  arq_dbc <- file.path(DIR, nome)
  origem  <- "local"
  if (!file.exists(arq_dbc)) {
    origem <- NA
    for (pasta_ftp in c("FINAIS", "PRELIM")) {
      message("Tentando ", pasta_ftp, "/", nome, " ...")
      if (baixar(paste0(FTP, "/", pasta_ftp, "/", nome), arq_dbc)) { origem <- pasta_ftp; break }
    }
    if (is.na(origem)) { message("!! Não encontrei ", nome, " no FTP; pulando ", ANO); next }
  }
  message(">> ", arq_dbc, " (", origem, ", ", round(file.size(arq_dbc) / 1e6, 1), " MB)")

  # ---------- 2. .dbc -> .dbf ----------
  arq_dbf <- sub("\\.dbc$", ".dbf", arq_dbc)
  if (!file.exists(arq_dbf) && CONVERSOR == "microdatasus") {
    # a base de chikungunya é pequena: lê tudo de uma vez e grava o CSV direto
    message(">> Lendo o .dbc com microdatasus (pode levar alguns minutos) ...")
    df <- get("read.dbc", envir = asNamespace("microdatasus"))(arq_dbc, as.is = TRUE)
    df[] <- lapply(df, function(x) { x <- trimws(as.character(x)); x[x == ""] <- NA; x })
    csv <- file.path(DIR, sprintf("chik_BR_%d_completo.csv", ANO))
    if (file.exists(csv)) file.remove(csv)
    gravar(df, csv)
    tb_cf <- table(ifelse(is.na(df$CLASSI_FIN), "(vazio)", df$CLASSI_FIN))
    tb_cr <- table(paste(df$CLASSI_FIN, df$CRITERIO, sep = " / "))
    cont_cf <- setNames(as.integer(tb_cf), names(tb_cf))
    cont_cr <- setNames(as.integer(tb_cr), names(tb_cr))
    campos <- names(df); rm(df); invisible(gc())
  } else if (!file.exists(arq_dbf)) {
    message(">> Descompactando .dbc -> .dbf ...")
    read.dbc::dbc2dbf(arq_dbc, arq_dbf)
  }

  # ---------- 3. Leitura do .dbf em blocos -> CSV (caminho do read.dbc) ----------
  if (file.exists(arq_dbf)) {
  con <- file(arq_dbf, "rb")
  hdr     <- readBin(con, "raw", 32)
  n_reg   <- readBin(hdr[5:8],   "integer", size = 4, endian = "little")
  tam_hdr <- readBin(hdr[9:10],  "integer", size = 2, signed = FALSE, endian = "little")
  tam_reg <- readBin(hdr[11:12], "integer", size = 2, signed = FALSE, endian = "little")
  desc    <- readBin(con, "raw", tam_hdr - 32)
  campos <- character(0); tams <- integer(0)
  for (i in seq(1, length(desc) - 31, by = 32)) {
    d <- desc[i:(i + 31)]
    if (d[1] == as.raw(0x0D)) break
    nm <- d[1:11]; campos <- c(campos, rawToChar(nm[nm != as.raw(0)]))
    tams <- c(tams, as.integer(d[17]))
  }
  fim <- 1 + cumsum(tams); ini <- fim - tams + 1   # byte 1 = flag de exclusão
  message(">> ", format(n_reg, big.mark = "."), " registros, ", length(campos), " colunas")

  csv <- file.path(DIR, sprintf("chik_BR_%d_completo.csv", ANO))
  if (file.exists(csv)) file.remove(csv)
  cont_cf <- integer(0); cont_cr <- integer(0); lidos <- 0L; t0 <- Sys.time()
  conta <- function(acum, x) {
    tb <- table(ifelse(is.na(x), "(vazio)", x))
    for (nm in names(tb)) acum[nm] <- sum(acum[nm], tb[[nm]], na.rm = TRUE)
    acum
  }
  while (lidos < n_reg) {
    k <- min(TAM_BLOCO, n_reg - lidos)
    r <- readBin(con, "raw", k * tam_reg)
    k <- length(r) %/% tam_reg
    if (k == 0) break
    lidos <- lidos + k
    m <- matrix(r[seq_len(k * tam_reg)], nrow = tam_reg)
    m <- m[, m[1, ] != as.raw(0x2A), drop = FALSE]          # remove excluídos (*)
    if (ncol(m) == 0) next
    df <- lapply(seq_along(campos), function(j) {
      s <- m[ini[j]:fim[j], , drop = FALSE]
      s[s == as.raw(0) | s == as.raw(0x0A) | s == as.raw(0x0D)] <- as.raw(0x20)
      x <- strsplit(rawToChar(as.vector(rbind(s, as.raw(0x0A)))), "\n", fixed = TRUE)[[1]]
      Encoding(x) <- "latin1"
      x <- trimws(enc2utf8(x))
      x[x == ""] <- NA
      x
    })
    names(df) <- campos
    df <- as.data.frame(df, stringsAsFactors = FALSE, check.names = FALSE)
    cont_cf <- conta(cont_cf, df$CLASSI_FIN)
    cont_cr <- conta(cont_cr, paste(df$CLASSI_FIN, df$CRITERIO, sep = " / "))
    gravar(df, csv)
    message(sprintf("  %s / %s registros (%.0f%%) - %.1f min",
                    format(lidos, big.mark = "."), format(n_reg, big.mark = "."),
                    100 * lidos / n_reg, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
  close(con)
  }

  # ---------- 4. Resumo ----------
  rotulos <- c("5" = "Descartado", "8" = "Inconclusivo", "10" = "Dengue",
               "11" = "Dengue c/ sinais de alarme", "12" = "Dengue grave",
               "13" = "Chikungunya", "(vazio)" = "Em investigação / sem classificação")
  cont <- data.frame(CLASSI_FIN = names(cont_cf), n = as.integer(cont_cf))
  cont$pct <- round(100 * cont$n / sum(cont$n), 1)
  cont$descricao <- ifelse(cont$CLASSI_FIN %in% names(rotulos), rotulos[cont$CLASSI_FIN], "Outro")
  cont <- cont[order(-cont$n), ]
  cr <- data.frame(CLASSI_FIN_CRITERIO = names(cont_cr), n = as.integer(cont_cr))
  cr <- cr[order(-cr$n), ]
  resumo <- c(
    sprintf("Resumo SINAN Chikungunya %d", ANO),
    paste("Arquivo:", arq_dbc, "-", origem),
    paste("Registros:", format(sum(cont$n), big.mark = "."), "| colunas:", length(campos)),
    paste("CSV:", csv),
    "", "Distribuição de CLASSI_FIN:",
    capture.output(print(cont, row.names = FALSE)),
    "", "CLASSI_FIN / CRITERIO (1 = laboratório, 2 = clínico-epidemiológico, 3 = em investigação):",
    capture.output(print(head(cr, 20), row.names = FALSE))
  )
  writeLines(resumo, sprintf("resumo_chik_%d.txt", ANO))
  cat(resumo, sep = "\n")
}

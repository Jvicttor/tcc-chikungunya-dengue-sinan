# =========================================================
# Limpeza e preparo da base de modelagem - SINAN Dengue / Chikungunya
#
# Alvos disponíveis (ALVOS):
#   gravidade       : 1 = dengue com alarme ou grave (11/12) ; 0 = dengue (10)
#   dengue_chik     : 1 = chikungunya confirmada (13)        ; 0 = dengue (10/11/12)
#   chik_descartado : 1 = chikungunya confirmada (13)        ; 0 = descartado (5)
#
# Entrada : dados/sinan_dengue/dengue_<ANO>_alvo.csv   (preparar_dengue.R; casos 10-12)
#           dados/sinan_chik/chik_BR_<ANO>_completo.csv (baixar_chikungunya.R)
# Saída   : dados/modelo/base_modelo_<ANO>_<ALVO>.csv e .rds
#           dados/modelo/resumo_base_modelo_<ANO>_<ALVO>.txt
#
# Regras vindas da análise exploratória (eda/classificacao_variaveis.csv):
#   - exclui linhas corrompidas, sem bloco de sintomas e com idade inválida
#   - mantém só variáveis conhecidas na notificação (sem vazamento)
#
# Requer: install.packages("data.table")
# =========================================================

# ---------------- CONFIGURAÇÃO ----------------
PASTA           <- "C:/Projetos/tcc"
ANOS            <- c(2024, 2025)  # 2024 = treino, 2025 = teste (gera uma base por ano)
if (exists(".ANOS_FORCADOS", inherits = FALSE)) ANOS <- .ANOS_FORCADOS  # usado pelo modelar_gravidade.R
ALVOS           <- c("dengue_chik", "chik_descartado")  # ou "gravidade" (veja o cabeçalho)
if (exists(".ALVOS_FORCADOS", inherits = FALSE)) ALVOS <- .ALVOS_FORCADOS  # usado pelo modelar_gravidade.R
INCLUIR_CAUTELA <- FALSE        # TRUE inclui escolaridade (50% vazia ou ignorada)
# ----------------------------------------------

if (!requireNamespace("data.table", quietly = TRUE))
  stop("Instale o pacote antes: install.packages('data.table')")
library(data.table)
setwd(PASTA)
dir.create("dados/modelo", recursive = TRUE, showWarnings = FALSE)

# fontes e classes válidas de cada alvo; 'positivo' = códigos que viram alvo = 1
arq_dengue <- function(ano) sprintf("dados/sinan_dengue/dengue_%d_alvo.csv", ano)
arq_chik   <- function(ano) sprintf("dados/sinan_chik/chik_BR_%d_completo.csv", ano)
DEF_ALVO <- list(
  gravidade       = list(fontes = list(list(f = arq_dengue, cl = c("10", "11", "12"))),
                         positivo = c("11", "12"),
                         texto = "1 = dengue com sinais de alarme ou grave (CLASSI_FIN 11/12); 0 = dengue (10)"),
  dengue_chik     = list(fontes = list(list(f = arq_dengue, cl = c("10", "11", "12")),
                                       list(f = arq_chik,   cl = "13")),
                         positivo = "13",
                         texto = "1 = chikungunya confirmada (13, arquivo CHIK); 0 = dengue (10/11/12, arquivo DENG)"),
  chik_descartado = list(fontes = list(list(f = arq_chik, cl = c("13", "5"))),
                         positivo = "13",
                         texto = "1 = chikungunya confirmada (13); 0 = suspeita descartada (5), ambos do arquivo CHIK")
)
stopifnot(all(ALVOS %in% names(DEF_ALVO)))

sintomas <- c("FEBRE", "MIALGIA", "CEFALEIA", "EXANTEMA", "VOMITO", "NAUSEA",
              "DOR_COSTAS", "CONJUNTVIT", "ARTRITE", "ARTRALGIA", "PETEQUIA_N",
              "LEUCOPENIA", "LACO", "DOR_RETRO")
comorb   <- c("DIABETES", "HEMATOLOG", "HEPATOPAT", "RENAL", "HIPERTENSA",
              "ACIDO_PEPT", "AUTO_IMUNE")
comorb_raras <- c("HEMATOLOG", "HEPATOPAT", "RENAL", "ACIDO_PEPT", "AUTO_IMUNE")
colunas  <- c("CLASSI_FIN", "NU_IDADE_N", "CS_SEXO", "CS_GESTANT", "CS_RACA",
              "CS_ESCOL_N", "SG_UF", "ID_MN_RESI", "DT_NOTIFIC", "DT_SIN_PRI",
              "SEM_PRI", "CRITERIO", sintomas, comorb, "MANI_HEMOR")

for (ALVO in ALVOS) for (ANO in ANOS) {
message("\n==================== ", ALVO, " - ", ANO, " ====================")
def <- DEF_ALVO[[ALVO]]

# ---------- 1. Leitura ----------
dt <- rbindlist(lapply(def$fontes, function(fo) {
  arq <- fo$f(ANO)
  if (!file.exists(arq)) stop("Não achei ", arq, ". Rode antes o script de download desse agravo para ", ANO)
  message(">> Lendo ", arq, " ...")
  x <- fread(arq, select = colunas, colClasses = "character",
             encoding = "UTF-8", na.strings = c("", "NA"))
  x <- x[CLASSI_FIN %in% fo$cl]
  message("   ", format(nrow(x), big.mark = "."), " linhas com CLASSI_FIN em ", paste(fo$cl, collapse = "/"))
  x
}), use.names = TRUE)
classes_validas <- unique(unlist(lapply(def$fontes, `[[`, "cl")))

# idade em anos (NU_IDADE_N: 1º dígito = unidade; 4025 = 25 anos, 3006 = 6 meses)
id <- suppressWarnings(as.integer(dt$NU_IDADE_N))
un <- id %/% 1000L
v  <- id %% 1000L
dt[, idade_anos := fcase(un == 4L, as.numeric(v),
                         un == 3L, v / 12,
                         un == 2L, v / 365,
                         un == 1L, v / 8760,
                         default = NA_real_)]
rm(id, un, v)

# ---------- 2. Exclusões (com registro) ----------
log_exc <- data.table(etapa = "Linhas lidas", removidos = 0L, restantes = nrow(dt))
filtrar <- function(etapa, manter) {
  manter[is.na(manter)] <- FALSE
  n0 <- nrow(dt)
  dt <<- dt[manter]
  log_exc <<- rbind(log_exc, data.table(etapa = etapa, removidos = n0 - nrow(dt),
                                        restantes = nrow(dt)))
}
filtrar(paste("CLASSI_FIN fora de", paste(classes_validas, collapse = "/")), dt$CLASSI_FIN %in% classes_validas)
# só "/" indica linha corrompida; "0" vem de outro sistema de origem (TP_SISTEMA = 0) e é válido
filtrar("Linha corrompida ('/' em campos antigos)", is.na(dt$MANI_HEMOR) | dt$MANI_HEMOR != "/")
filtrar("Bloco de sintomas inteiro vazio",
        rowSums(!is.na(dt[, ..sintomas])) > 0)
filtrar("Idade ausente ou acima de 110 anos",
        !is.na(dt$idade_anos) & dt$idade_anos <= 110)

# ---------- 3. Recodificação ----------
sn <- function(x) fifelse(x == "1", 1L, fifelse(x == "2", 0L, NA_integer_))  # 9 e vazio -> NA

base <- data.table(
  alvo        = as.integer(dt$CLASSI_FIN %in% def$positivo),
  idade_anos  = round(dt$idade_anos, 2),
  sexo_fem    = fifelse(dt$CS_SEXO == "F", 1L, fifelse(dt$CS_SEXO == "M", 0L, NA_integer_)),
  gestante    = fcase(dt$CS_GESTANT %in% c("1", "2", "3", "4"), 1L,
                      dt$CS_GESTANT %in% c("5", "6"), 0L,
                      default = NA_integer_)
)

raca_map <- c("1" = "Branca", "2" = "Preta", "3" = "Amarela", "4" = "Parda",
              "5" = "Indigena", "9" = "Ignorado")
base[, raca := unname(raca_map[dt$CS_RACA])]
base[is.na(raca), raca := "Ignorado"]

if (INCLUIR_CAUTELA) {
  esc <- dt$CS_ESCOL_N
  base[, escolaridade := fcase(
    esc %in% c("0", "1", "2", "3"), "Fundamental incompleto",
    esc %in% c("4", "5"),           "Fundamental completo",
    esc %in% c("6", "7"),           "Medio completo",
    esc == "8",                     "Superior completo",
    esc == "10",                    "Nao se aplica",
    default = "Ignorado")]
}

uf_map <- c("11"="RO","12"="AC","13"="AM","14"="RR","15"="PA","16"="AP","17"="TO",
            "21"="MA","22"="PI","23"="CE","24"="RN","25"="PB","26"="PE","27"="AL",
            "28"="SE","29"="BA","31"="MG","32"="ES","33"="RJ","35"="SP","41"="PR",
            "42"="SC","43"="RS","50"="MS","51"="MT","52"="GO","53"="DF")
reg_map <- c("1" = "Norte", "2" = "Nordeste", "3" = "Sudeste", "4" = "Sul", "5" = "Centro-Oeste")
base[, uf_resid  := unname(uf_map[dt$SG_UF])]
base[, regiao    := unname(reg_map[substr(dt$SG_UF, 1, 1)])]
base[, mun_resid := dt$ID_MN_RESI]   # código IBGE (6 dígitos); alta cardinalidade

dt_sint  <- as.IDate(dt$DT_SIN_PRI, format = "%Y%m%d")
dt_notif <- as.IDate(dt$DT_NOTIFIC, format = "%Y%m%d")
base[, mes_sintomas := month(dt_sint)]
base[, semana_epi   := as.integer(substr(dt$SEM_PRI, 5, 6))]
base[, atraso_notif := as.integer(dt_notif - dt_sint)]   # dias

for (s in sintomas) set(base, j = tolower(s), value = sn(dt[[s]]))
for (cm in comorb)  set(base, j = tolower(cm), value = sn(dt[[cm]]))
base[, n_sintomas     := rowSums(.SD, na.rm = TRUE), .SDcols = tolower(sintomas)]
base[, n_comorbidades := rowSums(.SD, na.rm = TRUE), .SDcols = tolower(comorb)]
base[, outras_comorbidades := as.integer(rowSums(.SD, na.rm = TRUE) > 0),
     .SDcols = tolower(comorb_raras)]
# auxiliar, NÃO é preditor (é vazamento): serve para a análise só com casos de laboratório
base[, criterio_lab := as.integer(!is.na(dt$CRITERIO) & dt$CRITERIO == "1")]

# ---------- 4. Saída ----------
sufixo  <- sprintf("%d_%s", ANO, ALVO)
arq_csv <- sprintf("dados/modelo/base_modelo_%s.csv", sufixo)
arq_rds <- sprintf("dados/modelo/base_modelo_%s.rds", sufixo)
fwrite(base, arq_csv)
saveRDS(base, arq_rds)

pct_na <- sort(round(100 * colMeans(is.na(base)), 1), decreasing = TRUE)
tab_alvo <- base[, .N, by = alvo][order(alvo)][, pct := round(100 * N / sum(N), 2)]
tab_lab  <- base[, .(n = .N, confirmados_lab = sum(criterio_lab),
                     pct_lab = round(100 * mean(criterio_lab), 1)), by = alvo][order(alvo)]

resumo <- c(
  sprintf("Base de modelagem - SINAN %d - alvo: %s", ANO, ALVO),
  def$texto,
  "",
  "Exclusões:",
  capture.output(print(log_exc, row.names = FALSE)),
  "",
  "Distribuição do alvo:",
  capture.output(print(tab_alvo, row.names = FALSE)),
  "",
  "Confirmação por laboratório (CRITERIO = 1), por classe:",
  capture.output(print(tab_lab, row.names = FALSE)),
  "",
  sprintf("Colunas: %d", ncol(base)),
  "",
  "% de valores ausentes por coluna (só as que têm algum):",
  capture.output(print(pct_na[pct_na > 0])),
  "",
  paste("Arquivos:", arq_csv, "e", arq_rds)
)
arq_resumo <- sprintf("dados/modelo/resumo_base_modelo_%s.txt", sufixo)
writeLines(resumo, arq_resumo)
cat(resumo, sep = "\n")

rm(dt, base, dt_sint, dt_notif); invisible(gc())
}

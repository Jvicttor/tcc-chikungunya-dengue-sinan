# Diagnóstico diferencial entre chikungunya e dengue com dados do SINAN/DATASUS

Código do TCC de **João Victor Passos Santos da Silva** (Ciência da Computação, DCOMP/UFS, 2026).
Orientador: Prof. Dr. Rodolfo Botto.

Os scripts reproduzem os resultados do artigo: classificação de casos confirmados de
chikungunya (classe positiva) contra casos confirmados de dengue, com regressão logística
e XGBoost, treino/validação em 2024 e teste em 2025.

## Requisitos

- R 4.6 (testado em Windows)
- Pacotes: `data.table`, `xgboost`, `Matrix`, `read.dbc` (os pacotes `stats` e `splines` já vêm com o R)

```r
install.packages(c("data.table", "xgboost", "Matrix", "read.dbc"))
```

- Memória: a base de dengue de 2024 tem mais de 6 milhões de registros; recomenda-se 16 GB de RAM.

## Dados

Os dados **não** estão incluídos (são públicos e muito grandes). Eles vêm do servidor de
transferência de arquivos do DATASUS:

- Dados: `ftp://ftp.datasus.gov.br/dissemin/publicos/SINAN/DADOS/FINAIS`
  (`DENGBR24.dbc`, `DENGBR25.dbc`, `CHIKBR24.dbc`, `CHIKBR25.dbc`)
- Dicionário de dados e ficha: `ftp://ftp.datasus.gov.br/dissemin/publicos/SINAN/DOCS`
  (arquivo `Docs_TAB_SINAN.zip`: `DENGON_DIC_DADOS.pdf` e `DENGON_FICHA.pdf`)

## Configuração

Em cada script, ajuste a variável `PASTA` (no topo do arquivo) para a pasta do projeto.
Todos os caminhos são relativos a ela.

## Ordem de execução

| Passo | Script | Entrada | Saída |
|---|---|---|---|
| 1 | `baixar_chikungunya.R` | FTP do DATASUS | `dados/sinan_chik/chik_BR_<ANO>_completo.csv` |
| 2 | (base de dengue, ver abaixo) | `DENGBR<aa>.dbc` | `dados/sinan_dengue/dengue_<ANO>_alvo.csv` |
| 3 | `preparar_base_modelo.R` | CSVs dos passos 1 e 2 | `dados/modelo/base_modelo_<ANO>_dengue_chik.rds` |
| 4 | `modelar.R` | bases do passo 3 | `resultados/dengue_chik/` (métricas, odds ratios, importância, gráficos) |

**Passo 2 (base de dengue).** O arquivo `dengue_<ANO>_alvo.csv` é o `DENGBR<aa>.dbc`
convertido para CSV com todas as colunas originais, pelo mesmo procedimento do
`baixar_chikungunya.R` (troque `CHIK` por `DENG` no nome do arquivo e a pasta de saída
por `dados/sinan_dengue`). O `preparar_base_modelo.R` seleciona sozinho os casos com
`CLASSI_FIN` 10, 11 e 12.

## Reprodutibilidade

- Semente aleatória fixada em 42.
- As versões finais dos arquivos do SINAN podem ser atualizadas pelo Ministério da Saúde;
  contagens podem diferir levemente das do artigo se os arquivos forem baixados em outra data.

## Uso de IA

O código foi desenvolvido com apoio do assistente Claude (Anthropic) e revisado pelo autor,
conforme declarado no artigo.

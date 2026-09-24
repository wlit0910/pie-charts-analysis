library(dplyr)
library(tidyr)

# ======================================================================
# --- KROK 1: Wczytanie danych ---
# ======================================================================
sciezka_pliku <- "C:/Users/wlito/OneDrive/Pulpit/Downloads/PMF KL 09.2026/DRIVER/data/3DRIVER_pie_new.csv"
df <- read.csv(sciezka_pliku, sep = ",")

df <- df %>%
  mutate(
    Gene = trimws(as.character(Gene)),
    Nazwa_grupy = trimws(as.character(Nazwa_grupy))
  )

# ======================================================================
# --- KROK 2: Definicja porównywanych grup i panelu ---
# ======================================================================
grupa_1 <- "JAK2"
grupa_2 <- "CALR"
grupa_3 <- "MPL"
grupa_4 <- "Triple Negative"

panel_genow <- c(
  'TP53', 'ATM', 'BRCA2', 'PLEKHG2', 'ASXL1', 'EZH2', 'ZMYM3', 'TET2', 'JAK2', 'MPL', 'CALR', 
  'C3', 'CFHR5', 'ACADS', 'BTD', 'COQ2', 'REN', 'AARS2', 'SNORD118', 'RYR3', 'COL9A2', 
  'FMN2', 'LAMB3', 'RPGR', 'SLC45A1', 'SLCO1B3', 'CDHR1', 'HMCN1', 'KIRREL2', 'IRF2BPL', 
  'IFIH1', 'RYR1', 'ABO', 'VPS13B', 'KRT83', 'VWA3B', 'STAG2', 'CUX1', 'CHEK2', 'MYCN', 
  'APC2', 'VWF'
)

# Filtrowanie do genów z panelu
df_clean <- df %>% filter(Gene %in% panel_genow)

# ======================================================================
# --- KROK 3: Wyznaczenie genów zmutowanych w 4 grupach ---
# ======================================================================
geny_jak2 <- df_clean %>% filter(Nazwa_grupy == grupa_1) %>% pull(Gene) %>% unique()
geny_calr <- df_clean %>% filter(Nazwa_grupy == grupa_2) %>% pull(Gene) %>% unique()
geny_mpl  <- df_clean %>% filter(Nazwa_grupy == grupa_3) %>% pull(Gene) %>% unique()
geny_tn   <- df_clean %>% filter(Nazwa_grupy == grupa_4) %>% pull(Gene) %>% unique()

# Podgląd liczności genów per grupa
cat("Liczba genów zmutowanych w poszczególnych grupach:\n")
cat(paste(" -", grupa_1, ":", length(geny_jak2), "\n"))
cat(paste(" -", grupa_2, ":", length(geny_calr), "\n"))
cat(paste(" -", grupa_3, ":", length(geny_mpl), "\n"))
cat(paste(" -", grupa_4, ":", length(geny_tn), "\n"))

# ======================================================================
# --- KROK 4: Wyrównanie długości kolumn do wspólnej ramki ---
# ======================================================================
max_len <- max(
  length(geny_jak2),
  length(geny_calr),
  length(geny_mpl),
  length(geny_tn)
)

col_jak2 <- c(geny_jak2, rep("", max_len - length(geny_jak2)))
col_calr <- c(geny_calr, rep("", max_len - length(geny_calr)))
col_mpl  <- c(geny_mpl,  rep("", max_len - length(geny_mpl)))
col_tn   <- c(geny_tn,   rep("", max_len - length(geny_tn)))

df_metascape_drivers <- data.frame(
  JAK2            = col_jak2,
  CALR            = col_calr,
  MPL             = col_mpl,
  Triple_Negative = col_tn,
  stringsAsFactors = FALSE
)

# ======================================================================
# --- KROK 5: Zapis do pliku CSV dla Metascape ---
# ======================================================================
sciezka_wyjsciowa <- "C:/Users/wlito/OneDrive/Pulpit/Downloads/metascape_4DRIVERS_input.csv"

write.csv(df_metascape_drivers, sciezka_wyjsciowa, row.names = FALSE, quote = FALSE)
cat(paste("\nZapisano plik wsadowy do:", sciezka_wyjsciowa, "\n"))

# ======================================================================
# --- DODATEK DIAGNOSTYCZNY: Prawdziwe geny unikalne dla 4 grup ---
# ======================================================================
unique_jak2 <- setdiff(geny_jak2, c(geny_calr, geny_mpl, geny_tn))
unique_calr <- setdiff(geny_calr, c(geny_jak2, geny_mpl, geny_tn))
unique_mpl  <- setdiff(geny_mpl,  c(geny_jak2, geny_calr, geny_tn))
unique_tn   <- setdiff(geny_tn,   c(geny_jak2, geny_calr, geny_mpl))
shared_all  <- Reduce(intersect, list(geny_jak2, geny_calr, geny_mpl, geny_tn))

cat("\n--- Diagnostyka nakładania się (Diagram Venna 4 zbiorów) ---\n")
cat("Unikalne wyłącznie dla JAK2 (n =", length(unique_jak2), "):", paste(unique_jak2, collapse = ", "), "\n")
cat("Unikalne wyłącznie dla CALR (n =", length(unique_calr), "):", paste(unique_calr, collapse = ", "), "\n")
cat("Unikalne wyłącznie dla MPL  (n =", length(unique_mpl),  "):", paste(unique_mpl, collapse = ", "), "\n")
cat("Unikalne wyłącznie dla TN   (n =", length(unique_tn),   "):", paste(unique_tn, collapse = ", "), "\n")
cat("Wspólne dla wszystkich 4 grup (Shared all, n =", length(shared_all), "):", paste(shared_all, collapse = ", "), "\n")

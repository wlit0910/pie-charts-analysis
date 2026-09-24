library(dplyr)
library(tidyr)

# ======================================================================
# --- KROK 1: Wczytanie i oczyszczenie danych ---
# ======================================================================
sciezka_pliku <- "C:/Users/wlito/OneDrive/Pulpit/Downloads/PMF KL 09.2026/BLASTS/dane/3BLASTS_pie_new.csv"
df <- read.csv(sciezka_pliku, sep = ",")

df <- df %>%
  mutate(
    Gene = trimws(as.character(Gene)),
    Nazwa_grupy = trimws(as.character(Nazwa_grupy))
  )

# ======================================================================
# --- KROK 2: Definicja parametrów i panelu genów ---
# ======================================================================
grupy_blastow <- c("0", "1", "2", "3")

panel_genow <- c(
  'ASXL1', 'EZH2', 'ZMYM3', 'TET2', 'JAK2', 'MPL', 'CALR', 'C3', 'CFHR5', 'ACADS', 'BTD',
  'COQ2', 'REN', 'AARS2', 'SNORD118', 'PLEKHG2', 'RYR3', 'COL9A2', 'FMN2', 'LAMB3', 'RPGR',
  'SLC45A1', 'SLCO1B3', 'CDHR1', 'HMCN1', 'KIRREL2', 'IRF2BPL', 'IFIH1', 'RYR1', 'ABO', 'VPS13B',
  'KRT83', 'VWA3B', 'STAG2', 'CUX1', 'ATM', 'CHEK2', 'BRCA2', 'MYCN', 'APC2', 'VWF'
)

# Filtrowanie danych do genów obecnych w panelu
df_clean <- df %>% filter(Gene %in% panel_genow)

# ======================================================================
# --- KROK 3: Wyznaczenie genów zmutowanych w 4 grupach blastów ---
# ======================================================================
geny_b0 <- df_clean %>% filter(Nazwa_grupy == "0") %>% pull(Gene) %>% unique()
geny_b1 <- df_clean %>% filter(Nazwa_grupy == "1") %>% pull(Gene) %>% unique()
geny_b2 <- df_clean %>% filter(Nazwa_grupy == "2") %>% pull(Gene) %>% unique()
geny_b3 <- df_clean %>% filter(Nazwa_grupy == "3") %>% pull(Gene) %>% unique()

cat("Liczba unikalnych zmutowanych genów w grupach blastów:\n")
cat(paste(" - Blasty 0 :", length(geny_b0), "\n"))
cat(paste(" - Blasty 1 :", length(geny_b1), "\n"))
cat(paste(" - Blasty 2 :", length(geny_b2), "\n"))
cat(paste(" - Blasty 3 :", length(geny_b3), "\n"))

# ======================================================================
# --- KROK 4: Wyrównanie długości kolumn do wspólnej ramki ---
# ======================================================================
max_len <- max(
  length(geny_b0),
  length(geny_b1),
  length(geny_b2),
  length(geny_b3)
)

col_b0 <- c(geny_b0, rep("", max_len - length(geny_b0)))
col_b1 <- c(geny_b1, rep("", max_len - length(geny_b1)))
col_b2 <- c(geny_b2, rep("", max_len - length(geny_b2)))
col_b3 <- c(geny_b3, rep("", max_len - length(geny_b3)))

# Nazwy kolumn czytelne dla Metascape (bez samych cyfr, co zapobiega błędom parsowania)
df_metascape_blasts <- data.frame(
  Blasts_0 = col_b0,
  Blasts_1 = col_b1,
  Blasts_2 = col_b2,
  Blasts_3 = col_b3,
  stringsAsFactors = FALSE
)

# ======================================================================
# --- KROK 5: Zapis pliku CSV dla Metascape ---
# ======================================================================
sciezka_wyjsciowa <- "C:/Users/wlito/OneDrive/Pulpit/Downloads/Metascape_4BLASTS_input.csv"

write.csv(df_metascape_blasts, sciezka_wyjsciowa, row.names = FALSE, quote = FALSE)
cat(paste("\nZapisano gotowy plik wsadowy do:", sciezka_wyjsciowa, "\n"))

# ==================================================================s====
# --- DIAGNOSTYKA: Weryfikacja unikalności i nakładania się genów ---
# ======================================================================
unique_b0 <- setdiff(geny_b0, c(geny_b1, geny_b2, geny_b3))
unique_b1 <- setdiff(geny_b1, c(geny_b0, geny_b2, geny_b3))
unique_b2 <- setdiff(geny_b2, c(geny_b0, geny_b1, geny_b3))
unique_b3 <- setdiff(geny_b3, c(geny_b0, geny_b1, geny_b2))
shared_all <- Reduce(intersect, list(geny_b0, geny_b1, geny_b2, geny_b3))

cat("\n--- Diagnostyka nakładania się genów między blastami ---\n")
cat("Unikalne wyłącznie dla Blasty 0 (n =", length(unique_b0), "):", paste(unique_b0, collapse = ", "), "\n")
cat("Unikalne wyłącznie dla Blasty 1 (n =", length(unique_b1), "):", paste(unique_b1, collapse = ", "), "\n")
cat("Unikalne wyłącznie dla Blasty 2 (n =", length(unique_b2), "):", paste(unique_b2, collapse = ", "), "\n")
cat("Unikalne wyłącznie dla Blasty 3 (n =", length(unique_b3), "):", paste(unique_b3, collapse = ", "), "\n")
cat("Wspólne dla wszystkich 4 grup (Shared all, n =", length(shared_all), "):", paste(shared_all, collapse = ", "), "\n")

library(dplyr)
library(tidyr)

# ======================================================================
# --- KROK 1: Wczytanie danych ---
# ======================================================================
sciezka_pliku <- "C:/Users/wlito/OneDrive/Pulpit/Downloads/PMF KL 09.2026/DRIVER/dane/3DRIVER_pie_new.csv"
df <- read.csv(sciezka_pliku, sep = ",")

df <- df %>%
  mutate(
    Gene = trimws(as.character(Gene)),
    Nazwa_grupy = trimws(as.character(Nazwa_grupy))
  )

print(df$Nazwa_grupy)

# ======================================================================
# --- KROK 2: Definicja porównywanych grup ---
# ======================================================================

grupa_1 <- "<=60"
grupa_2 <- ">60"

# Panel badanych genów
panel_genow <- c(
  'ASXL1', 'EZH2', 'ZMYM3', 'TET2', 'JAK2', 'MPL', 'CALR', 'C3', 'CFHR5', 'ACADS', 'BTD',
  'COQ2', 'REN', 'AARS2', 'SNORD118', 'PLEKHG2', 'RYR3', 'COL9A2', 'FMN2', 'LAMB3', 'RPGR',
  'SLC45A1', 'SLCO1B3', 'CDHR1', 'HMCN1', 'KIRREL2', 'IRF2BPL', 'IFIH1', 'RYR1', 'ABO', 'VPS13B',
  'KRT83', 'VWA3B', 'STAG2', 'CUX1', 'ATM', 'CHEK2', 'BRCA2', 'MYCN', 'APC2', 'VWF'
)

# ======================================================================
# --- KROK 3: Wyznaczenie genów zmutowanych w poszczególnych grupach ---
# ======================================================================
df_clean <- df %>% filter(Gene %in% panel_genow)

geny_g1 <- df_clean %>% 
  filter(Nazwa_grupy == grupa_1) %>% 
  pull(Gene) %>% 
  unique()

geny_g2 <- df_clean %>% 
  filter(Nazwa_grupy == grupa_2) %>% 
  pull(Gene) %>% 
  unique()

# ======================================================================
# --- KROK 4: Logika diagramu Venna (Unique 1, Unique 2, Shared) ---
# ======================================================================
unique_g1 <- setdiff(geny_g1, geny_g2)
unique_g2 <- setdiff(geny_g2, geny_g1)
shared_g  <- intersect(geny_g1, geny_g2)

cat("Podsumowanie podziału genów:\n")
cat(paste("Unikalne dla", grupa_1, ":", length(unique_g1), "\n"))
cat(paste("Unikalne dla", grupa_2, ":", length(unique_g2), "\n"))
cat(paste("Wspólne (Shared) :", length(shared_g), "\n"))

# ======================================================================
# --- KROK 5: Zbudowanie wyrównanej tabeli i eksport CSV ---
# ======================================================================
max_len <- max(length(unique_g1), length(unique_g2), length(shared_g))

# Wyrównanie długości wektorów pustymi stringami
col_g1 <- c(unique_g1, rep("", max_len - length(unique_g1)))
col_g2 <- c(unique_g2, rep("", max_len - length(unique_g2)))
col_sh <- c(shared_g,  rep("", max_len - length(shared_g)))

df_metascape <- data.frame(
  Mlodsi_Unique = col_g1,
  Starsi_Unique     = col_g2,
  Shared           = col_sh,
  stringsAsFactors = FALSE
)

# Zapisanie pliku CSV
sciezka_wyjsciowa <- "C:/Users/wlito/OneDrive/Pulpit/Downloads/Age60_input.csv"
write.csv(df_metascape, sciezka_wyjsciowa, row.names = FALSE, quote = FALSE)

cat(paste("\nZapisano gotowy plik do:", sciezka_wyjsciowa, "\n"))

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
# --- KROK 2: Parametry grup blastów ---
# ======================================================================
nazwy_grup <- c("0", "1", "2", "3")
licznosci_grup <- c("0" = 51, "1" = 6, "2" = 7, "3" = 7)

# ======================================================================
# --- KROK 3: Słownik kategorii funkcjonalnych ---
# ======================================================================
kategorie_map <- c(
  # Chromatin & Epigenetics
  'ASXL1'    = 'Chromatin modification',
  'EZH2'     = 'Chromatin modification',
  'ZMYM3'    = 'Chromatin modification',
  'TET2'     = 'DNA methylation',
  
  # Signaling
  'JAK2'     = 'Signaling',
  'MPL'      = 'Signaling',
  'CALR'     = 'Signaling',
  'PLEKHG2'  = 'Signaling',
  'RPGR'     = 'Signaling',
  'APC2'     = 'Signaling',
  'VWF'      = 'Signaling',
  'RYR3'     = 'Calcium Channel; Signaling',
  'RYR1'     = 'Calcium Channel; Signaling',
  
  # Immune Response
  'C3'       = 'Immune Response',
  'CFHR5'    = 'Immune Response',
  'IFIH1'    = 'Immune Response',
  
  # Metabolism & Enzymes
  'ACADS'    = 'Metabolism & Enzymes',
  'BTD'      = 'Metabolism & Enzymes',
  'COQ2'     = 'Metabolism & Enzymes',
  'REN'      = 'Metabolism & Enzymes',
  'ABO'      = 'Metabolism & Enzymes',
  
  # RNA Processing & Translation
  'AARS2'    = 'RNA Processing & Translation',
  'SNORD118' = 'RNA Processing & Translation',
  
  # Structural, Cytoskeleton & Adhesion
  'COL9A2'   = 'Structural',
  'FMN2'     = 'Cytoskeleton Organization',
  'LAMB3'    = 'Cell Adhesion & ECM',
  'KIRREL2'  = 'Cell Adhesion & ECM',
  'CDHR1'    = 'Adhesion; Calcium Ion Binding',
  'HMCN1'    = 'Adhesion; ECM; Calcium Ion Binding',
  'KRT83'    = 'Structural / Cytoskeleton',
  
  # Transport & Trafficking
  'SLC45A1'  = 'Transport',
  'SLCO1B3'  = 'Transport',
  'VPS13B'   = 'Protein Trafficking',
  
  # Połączona kategoria
  'IRF2BPL'  = 'Transcription & DNA Repair / Transport',
  'STAG2'    = 'Transcription & DNA Repair / Transport',
  'CUX1'     = 'Transcription & DNA Repair / Transport',
  'MYCN'     = 'Transcription & DNA Repair / Transport',
  'VWA3B'    = 'Transcription & DNA Repair / Transport',
  'ATM'      = 'Transcription & DNA Repair / Transport',
  'CHEK2'    = 'Transcription & DNA Repair / Transport',
  'BRCA2'    = 'Transcription & DNA Repair / Transport'
)

# ======================================================================
# --- KROK 4: Dołączenie adnotacji i eksport pełnego pliku ---
# ======================================================================
df_annotated <- df %>%
  mutate(Kategoria = unname(kategorie_map[Gene]))

sciezka_export_adnotowane <- "C:/Users/wlito/OneDrive/Pulpit/Downloads/PMF KL 09.2026/BLASTS/dane/dane_adnotowane_z_kategoriami.csv"
write.csv(df_annotated, sciezka_export_adnotowane, row.names = FALSE)
cat(paste("Zapisano pełne dane z kategoriami do:", sciezka_export_adnotowane, "\n"))

# Filtrujemy dane do badanych 4 grup blastów i genów ze słownika
df_kat <- df_annotated %>%
  filter(!is.na(Kategoria)) %>%
  filter(Nazwa_grupy %in% nazwy_grup)

wszystkie_kategorie <- unique(unname(kategorie_map))
kategorie_aktywne <- intersect(wszystkie_kategorie, unique(df_kat$Kategoria))

# ======================================================================
# --- KROK 5: Zliczanie unikalnych pacjentów i eksport zliczeń ---
# ======================================================================
wyniki_counts_kat <- df_kat %>%
  filter(Kategoria %in% kategorie_aktywne) %>%
  group_by(Kategoria, Nazwa_grupy) %>%
  summarise(
    n_mutowanych_pacjentow = n_distinct(PMF_ID),
    lista_pacjentow = paste(sort(unique(PMF_ID)), collapse = "; "),
    .groups = 'drop'
  ) %>%
  complete(Kategoria = kategorie_aktywne,
           Nazwa_grupy = nazwy_grup,
           fill = list(n_mutowanych_pacjentow = 0, lista_pacjentow = "")) %>%
  mutate(
    N_pacjentow_w_grupie = unname(licznosci_grup[Nazwa_grupy]),
    Odsetek_pacjentow_pct = round((n_mutowanych_pacjentow / N_pacjentow_w_grupie) * 100, 1)
  )

sciezka_export_zliczenia <- "C:/Users/wlito/OneDrive/Pulpit/Downloads/zliczenia_pacjentow_do_statystyki.csv"
write.csv(wyniki_counts_kat, sciezka_export_zliczenia, row.names = FALSE)
cat(paste("Zapisano dokładną tabelę zliczeń pacjentów do:", sciezka_export_zliczenia, "\n"))

# ======================================================================
# --- KROK 6: Test Fishera 4x2 ---
# ======================================================================
przeprowadz_fishera_4g_kat <- function(kat_name, data, counts_vec, group_names) {
  
  m0 <- data %>% filter(Kategoria == kat_name & Nazwa_grupy == group_names[1]) %>% pull(n_mutowanych_pacjentow)
  m1 <- data %>% filter(Kategoria == kat_name & Nazwa_grupy == group_names[2]) %>% pull(n_mutowanych_pacjentow)
  m2 <- data %>% filter(Kategoria == kat_name & Nazwa_grupy == group_names[3]) %>% pull(n_mutowanych_pacjentow)
  m3 <- data %>% filter(Kategoria == kat_name & Nazwa_grupy == group_names[4]) %>% pull(n_mutowanych_pacjentow)
  
  m0 <- ifelse(length(m0) == 0, 0, m0)
  m1 <- ifelse(length(m1) == 0, 0, m1)
  m2 <- ifelse(length(m2) == 0, 0, m2)
  m3 <- ifelse(length(m3) == 0, 0, m3)
  
  n0 <- unname(counts_vec[group_names[1]])
  n1 <- unname(counts_vec[group_names[2]])
  n2 <- unname(counts_vec[group_names[3]])
  n3 <- unname(counts_vec[group_names[4]])
  
  tabela <- matrix(
    c(m0, n0 - m0,
      m1, n1 - m1,
      m2, n2 - m2,
      m3, n3 - m3),
    nrow = 4,
    byrow = TRUE
  )
  
  test <- tryCatch(
    fisher.test(tabela),
    error = function(e) fisher.test(tabela, simulate.p.value = TRUE, B = 1e5)
  )
  
  return(data.frame(
    Kategoria_funkcjonalna = kat_name,
    Blasty_0_n   = m0,
    Blasty_0_pct = round((m0 / n0) * 100, 1),
    Blasty_1_n   = m1,
    Blasty_1_pct = round((m1 / n1) * 100, 1),
    Blasty_2_n   = m2,
    Blasty_2_pct = round((m2 / n2) * 100, 1),
    Blasty_3_n   = m3,
    Blasty_3_pct = round((m3 / n3) * 100, 1),
    P_value      = test$p.value
  ))
}

# ======================================================================
# --- KROK 7: Obliczenia i prezentacja wyników ---
# ======================================================================
results_blasts_kat <- do.call(rbind, lapply(kategorie_aktywne, function(k) {
  przeprowadz_fishera_4g_kat(k, wyniki_counts_kat, licznosci_grup, nazwy_grup)
}))

results_blasts_kat$P_adj <- p.adjust(results_blasts_kat$P_value, method = "BH")

results_blasts_kat <- results_blasts_kat %>%
  arrange(P_value) %>%
  mutate(
    P_value = formatC(P_value, format = "f", digits = 8, decimal.mark = ","),
    P_adj   = formatC(P_adj,   format = "f", digits = 8, decimal.mark = ",")
  ) %>%
  select(
    Kategoria_funkcjonalna, P_value, P_adj,
    Blasty_0_n, Blasty_0_pct,
    Blasty_1_n, Blasty_1_pct,
    Blasty_2_n, Blasty_2_pct,
    Blasty_3_n, Blasty_3_pct
  )

rownames(results_blasts_kat) <- NULL

print(results_blasts_kat)

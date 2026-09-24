library(dplyr)
library(tidyr)

# ======================================================================
# --- KROK 1: Wczytanie i przygotowanie danych ---
# ======================================================================
sciezka_danych <- "C:/Users/wlito/OneDrive/Pulpit/Downloads/PMF KL 09.2026/DRIVER/data/3DRIVER_pie_new.csv"
df <- read.csv(sciezka_danych, sep = ",")

df <- df %>%
  mutate(
    Gene = trimws(as.character(Gene)),
    Nazwa_grupy = trimws(as.character(Nazwa_grupy))
  )

print("Znalezione grupy w pliku:")
print(unique(df$Nazwa_grupy))

# ======================================================================
# --- KROK 2: Parametry grup driverowych ---
# ======================================================================
nazwy_driverow <- c("JAK2", "CALR", "MPL", "Triple Negative")
licznosci_driverow <- c(
  "JAK2" = 34,
  "CALR" = 15,
  "MPL" = 4,
  "Triple Negative" = 18
)

# Geny wykluczane z analizy funkcjonalnej (drivery)
drivery_do_usuniecia <- c("JAK2", "CALR", "MPL")

# ======================================================================
# --- KROK 3: Słownik kategorii funkcjonalnych (bez driverów) ---
# ======================================================================
kategorie_map <- c(
  # Chromatin & Epigenetics
  'ASXL1'    = 'Chromatin modification',
  'EZH2'     = 'Chromatin modification',
  'ZMYM3'    = 'Chromatin modification',
  'TET2'     = 'DNA methylation',
  
  # Signaling (POZOSTAŁE GENY - bez JAK2, CALR, MPL)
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
  
  # Połączona grupa: Transcription Factor + Transcription / DNA Repair / Transport + TP53
  'IRF2BPL'  = 'Transcription & DNA Repair / Transport',
  'STAG2'    = 'Transcription & DNA Repair / Transport',
  'CUX1'     = 'Transcription & DNA Repair / Transport',
  'MYCN'     = 'Transcription & DNA Repair / Transport',
  'VWA3B'    = 'Transcription & DNA Repair / Transport',
  'ATM'      = 'Transcription & DNA Repair / Transport',
  'CHEK2'    = 'Transcription & DNA Repair / Transport',
  'BRCA2'    = 'Transcription & DNA Repair / Transport',
  'TP53'     = 'Transcription & DNA Repair / Transport'
)

# Filtrujemy dane: wyrzucamy mutacje w driverach, mapujemy kategorie, filtrujemy grupy
df_kat <- df %>%
  filter(!Gene %in% drivery_do_usuniecia) %>%
  filter(Gene %in% names(kategorie_map)) %>%
  mutate(Kategoria = unname(kategorie_map[Gene])) %>%
  filter(Nazwa_grupy %in% nazwy_driverow)

wszystkie_kategorie <- unique(unname(kategorie_map))

# ======================================================================
# --- KROK 4: Filtrowanie kategorii o zerowej częstości ---
# ======================================================================
kategorie_aktywne <- intersect(wszystkie_kategorie, unique(df_kat$Kategoria))
kategorie_wykluczone <- setdiff(wszystkie_kategorie, kategorie_aktywne)

print("------------------------------------------------------------")
print(paste("Liczba wszystkich zdefiniowanych kategorii:", length(wszystkie_kategorie)))
print(paste("Liczba kategorii obecnych po wykluczeniu driverów:", length(kategorie_aktywne)))
if (length(kategorie_wykluczone) > 0) {
  print("Kategorie o zerowej częstości (wykluczone z testowania):")
  print(kategorie_wykluczone)
}
print("------------------------------------------------------------")

# ======================================================================
# --- KROK 5: Zliczanie unikalnych pacjentów per kategoria i grupa ---
# ======================================================================
wyniki_counts_kat <- df_kat %>%
  filter(Kategoria %in% kategorie_aktywne) %>%
  group_by(Kategoria, Nazwa_grupy) %>%
  summarise(n_mutowanych = n_distinct(PMF_ID), .groups = 'drop') %>%
  complete(Kategoria = kategorie_aktywne,
           Nazwa_grupy = nazwy_driverow,
           fill = list(n_mutowanych = 0))

# ======================================================================
# --- KROK 6: Funkcja testu Fishera 4x2 dla kategorii ---
# ======================================================================
przeprowadz_fishera_4g_kat <- function(kat_name, data, counts_vec, group_names) {
  
  m_jak2 <- data %>% filter(Kategoria == kat_name & Nazwa_grupy == group_names[1]) %>% pull(n_mutowanych)
  m_calr <- data %>% filter(Kategoria == kat_name & Nazwa_grupy == group_names[2]) %>% pull(n_mutowanych)
  m_mpl  <- data %>% filter(Kategoria == kat_name & Nazwa_grupy == group_names[3]) %>% pull(n_mutowanych)
  m_tn   <- data %>% filter(Kategoria == kat_name & Nazwa_grupy == group_names[4]) %>% pull(n_mutowanych)
  
  m_jak2 <- ifelse(length(m_jak2) == 0, 0, m_jak2)
  m_calr <- ifelse(length(m_calr) == 0, 0, m_calr)
  m_mpl  <- ifelse(length(m_mpl) == 0, 0, m_mpl)
  m_tn   <- ifelse(length(m_tn) == 0, 0, m_tn)
  
  n_jak2 <- unname(counts_vec[group_names[1]])
  n_calr <- unname(counts_vec[group_names[2]])
  n_mpl  <- unname(counts_vec[group_names[3]])
  n_tn   <- unname(counts_vec[group_names[4]])
  
  tabela <- matrix(
    c(m_jak2, n_jak2 - m_jak2,
      m_calr, n_calr - m_calr,
      m_mpl,  n_mpl - m_mpl,
      m_tn,   n_tn - m_tn),
    nrow = 4,
    byrow = TRUE
  )
  
  test <- tryCatch(
    fisher.test(tabela),
    error = function(e) fisher.test(tabela, simulate.p.value = TRUE, B = 1e5)
  )
  
  return(data.frame(
    Kategoria_funkcjonalna = kat_name,
    JAK2_n = m_jak2,
    JAK2_pct = round((m_jak2 / n_jak2) * 100, 1),
    CALR_n = m_calr,
    CALR_pct = round((m_calr / n_calr) * 100, 1),
    MPL_n = m_mpl,
    MPL_pct = round((m_mpl / n_mpl) * 100, 1),
    TN_n = m_tn,
    TN_pct = round((m_tn / n_tn) * 100, 1),
    P_value = test$p.value
  ))
}

# ======================================================================
# --- KROK 7: Uruchomienie testów, korekta BH i formatowanie ---
# ======================================================================
results_drivers_kat <- do.call(rbind, lapply(kategorie_aktywne, function(k) {
  przeprowadz_fishera_4g_kat(k, wyniki_counts_kat, licznosci_driverow, nazwy_driverow)
}))

results_drivers_kat$P_adj <- p.adjust(results_drivers_kat$P_value, method = "BH")

results_drivers_kat <- results_drivers_kat %>%
  arrange(P_value)

results_drivers_kat <- results_drivers_kat %>%
  mutate(
    P_value = formatC(P_value, format = "f", digits = 8, decimal.mark = ","),
    P_adj   = formatC(P_adj,   format = "f", digits = 8, decimal.mark = ",")
  ) %>%
  select(
    Kategoria_funkcjonalna, P_value, P_adj,
    JAK2_n, JAK2_pct,
    CALR_n, CALR_pct,
    MPL_n, MPL_pct,
    TN_n, TN_pct
  )

rownames(results_drivers_kat) <- NULL

print(results_drivers_kat)

# write.csv(results_drivers_kat, "C:/Users/wlito/OneDrive/Pulpit/Downloads/funkcje_istotnosc_DRIVERS_noDrivers.csv", row.names = FALSE)
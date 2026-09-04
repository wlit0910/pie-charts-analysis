library(dplyr)
library(tidyr)

# ======================================================================
# --- KROK 1: Wczytanie i oczyszczenie danych ---
# ======================================================================
sciezka_danych <- "C:/Users/wlito/OneDrive/Pulpit/Downloads/PMF KL 09.2026/DRIVER/data/3DRIVER_pie_new.csv" # podmień na ścieżkę do pliku z driverami
df <- read.csv(sciezka_danych, sep=",")

df <- df %>%
  mutate(
    Gene = trimws(as.character(Gene)),
    Nazwa_grupy = trimws(as.character(Nazwa_grupy))
  )

# Weryfikacja grup w pliku
print("Znalezione grupy driverów w pliku:")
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

# Lista genów panelowych 
geny_do_sprawdzenia <- c(
  'ASXL1', 'EZH2', 'ZMYM3', 'TET2', 'JAK2', 'MPL', 'CALR', 'C3', 'CFHR5', 'ACADS', 'BTD',
  'COQ2', 'REN', 'AARS2', 'SNORD118', 'PLEKHG2', 'RYR3', 'COL9A2', 'FMN2', 'LAMB3', 'RPGR',
  'SLC45A1', 'SLCO1B3', 'CDHR1', 'HMCN1', 'KIRREL2', 'IRF2BPL', 'IFIH1', 'RYR1', 'ABO', 'VPS13B',
  'KRT83', 'VWA3B', 'STAG2', 'CUX1', 'ATM', 'CHEK2', 'BRCA2', 'MYCN', 'APC2', 'VWF'
)

# ======================================================================
# --- KROK 3: Zliczanie mutacji per gen i grupa driverowa ---
# ======================================================================
wyniki_counts_drivers <- df %>%
  filter(Gene %in% geny_do_sprawdzenia) %>%
  group_by(Gene, Nazwa_grupy) %>%
  summarise(n_mutowanych = n_distinct(PMF_ID), .groups = 'drop') %>%
  complete(Gene = geny_do_sprawdzenia,
           Nazwa_grupy = nazwy_driverow,
           fill = list(n_mutowanych = 0))

# ======================================================================
# --- KROK 4: Test Fishera 4x2 z symulacją Monte Carlo ---
# ======================================================================
przeprowadz_fishera_drivery <- function(gene_name, data, counts_vec, group_names) {
  
  m_jak2 <- data %>% filter(Gene == gene_name & Nazwa_grupy == group_names[1]) %>% pull(n_mutowanych)
  m_calr <- data %>% filter(Gene == gene_name & Nazwa_grupy == group_names[2]) %>% pull(n_mutowanych)
  m_mpl  <- data %>% filter(Gene == gene_name & Nazwa_grupy == group_names[3]) %>% pull(n_mutowanych)
  m_tn   <- data %>% filter(Gene == gene_name & Nazwa_grupy == group_names[4]) %>% pull(n_mutowanych)
  
  m_jak2 <- ifelse(length(m_jak2) == 0, 0, m_jak2)
  m_calr <- ifelse(length(m_calr) == 0, 0, m_calr)
  m_mpl  <- ifelse(length(m_mpl) == 0, 0, m_mpl)
  m_tn   <- ifelse(length(m_tn) == 0, 0, m_tn)
  
  # unname() chroni przed zniekształcaniem nazw wierszy
  n_jak2 <- unname(counts_vec[group_names[1]])
  n_calr <- unname(counts_vec[group_names[2]])
  n_mpl  <- unname(counts_vec[group_names[3]])
  n_tn   <- unname(counts_vec[group_names[4]])
  
  # Tabela 4x2
  tabela <- matrix(
    c(m_jak2, n_jak2 - m_jak2,
      m_calr, n_calr - m_calr,
      m_mpl,  n_mpl - m_mpl,
      m_tn,   n_tn - m_tn),
    nrow = 4,
    byrow = TRUE
  )
  
  # Fisher z Monte Carlo (dla MPL z małymi liczbami)
  test <- tryCatch(
    fisher.test(tabela),
    error = function(e) fisher.test(tabela, simulate.p.value = TRUE, B = 1e5)
  )
  
  return(data.frame(
    Gen = gene_name,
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
# --- KROK 5: Uruchomienie i korekta BH ---
# ======================================================================
results_drivers <- do.call(rbind, lapply(geny_do_sprawdzenia, function(g) {
  przeprowadz_fishera_drivery(g, wyniki_counts_drivers, licznosci_driverow, nazwy_driverow)
}))

# 1. Korekta wielokrotnego testowania (liczona na surowych liczbach!)
results_drivers$P_adj <- p.adjust(results_drivers$P_value, method = "BH")

# 2. Sortowanie po najmniejszym P_value (zanim zamienimy na tekst)
results_drivers <- results_drivers %>%
  arrange(P_value)

# 3. Formatowanie P_value i P_adj: brak notacji naukowej + polski przecinek
# digits = 8 kontroluje liczbę miejsc po przecinku (możesz zwiększyć np. do 12)
results_drivers <- results_drivers %>%
  mutate(
    P_value = formatC(P_value, format = "f", digits = 22, decimal.mark = ","),
    P_adj   = formatC(P_adj,   format = "f", digits = 22, decimal.mark = ",")
  )

# 4. Ostateczny układ kolumn
results_drivers <- results_drivers %>%
  select(
    Gen, P_value, P_adj,
    JAK2_n, JAK2_pct,
    CALR_n, CALR_pct,
    MPL_n, MPL_pct,
    TN_n, TN_pct
  )

# 5. Czyste indeksy 1, 2, 3...
rownames(results_drivers) <- NULL

print(results_drivers)

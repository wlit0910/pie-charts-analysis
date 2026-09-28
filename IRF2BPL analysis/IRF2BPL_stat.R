library(dplyr)
library(tidyr)

# ======================================================================
# --- KROK 1: Wczytanie i oczyszczenie danych ---
# ======================================================================
sciezka_danych <- "C:/Users/wlito/OneDrive/Pulpit/Downloads/PMF KL 09.2026/DRIVER/data/3DRIVER_pie_new.csv"
df <- read.csv(sciezka_danych, sep=",")

df <- df %>%
  mutate(
    Gene = trimws(as.character(Gene)),
    Nazwa_grupy = trimws(as.character(Nazwa_grupy)),
    PMF_ID = trimws(as.character(PMF_ID))
  )

# ======================================================================
# --- KROK 2: Identyfikacja kohorty pacjentów z mutacją w IRF2BPL ---
# ======================================================================
pacjenci_irf2bpl <- df %>%
  filter(Gene == "IRF2BPL") %>%
  pull(PMF_ID) %>%
  unique()

cat("Łączna liczba pacjentów z mutacją IRF2BPL w zbiorze:", length(pacjenci_irf2bpl), "\n")

# Przypisanie pacjentów IRF2BPL+ do grup driverowych (zgodnie z definicją w pliku)
df_irf2bpl_patients <- df %>%
  filter(PMF_ID %in% pacjenci_irf2bpl) %>%
  select(PMF_ID, Nazwa_grupy) %>%
  distinct()

nazwy_driverow <- c("JAK2", "CALR", "MPL", "Triple Negative")

# Obliczenie rzeczywistych mianowników dla nosicieli IRF2BPL
licznosci_irf2bpl <- sapply(nazwy_driverow, function(grp) {
  df_irf2bpl_patients %>% filter(Nazwa_grupy == grp) %>% pull(PMF_ID) %>% n_distinct()
})

cat("\nLiczba pacjentów IRF2BPL+ w poszczególnych grupach driverowych:\n")
print(licznosci_irf2bpl)

# ======================================================================
# --- KROK 3: Wykluczenie genów (IRF2BPL oraz JAK2, CALR, MPL) ---
# ======================================================================
geny_do_wykluczenia <- c("IRF2BPL", "JAK2", "CALR", "MPL")

geny_panelowe <- c(
  'TP53','ATM','BRCA2','PLEKHG2','ASXL1', 'EZH2', 'ZMYM3', 'TET2', 'JAK2', 'MPL', 'CALR', 
  'C3', 'CFHR5', 'ACADS', 'BTD', 'COQ2', 'REN', 'AARS2', 'SNORD118', 'RYR3', 'COL9A2', 
  'FMN2', 'LAMB3', 'RPGR', 'SLC45A1', 'SLCO1B3', 'CDHR1', 'HMCN1', 'KIRREL2', 'IRF2BPL', 
  'IFIH1', 'RYR1', 'ABO', 'VPS13B', 'KRT83', 'VWA3B', 'STAG2', 'CUX1', 'CHEK2', 'MYCN', 
  'APC2', 'VWF'
)

# Zbiór potencjalnych genów współwystępujących
geny_kandydaci <- setdiff(geny_panelowe, geny_do_wykluczenia)

# ======================================================================
# --- KROK 4: Filtrowanie danych i genów o zerowej częstości ---
# ======================================================================
df_irf_sub <- df %>%
  filter(PMF_ID %in% pacjenci_irf2bpl) %>%
  filter(Nazwa_grupy %in% nazwy_driverow) %>%
  filter(Gene %in% geny_kandydaci)

# Sprawdzamy, które geny faktycznie wystąpiły u tych chorych choć 1 raz
geny_aktywne <- intersect(geny_kandydaci, unique(df_irf_sub$Gene))
geny_zera <- setdiff(geny_kandydaci, geny_aktywne)

cat("\nLiczba genów testowanych po wykluczeniu zer (n =", length(geny_aktywne), ")\n")
if(length(geny_zera) > 0) {
  cat("Geny bez żadnej dodatkowej ko-mutacji u pacjentów IRF2BPL+ (pominięte w teście):\n")
  print(geny_zera)
}

# Zliczanie unikalnych chorych per gen i podgrupa driverowa
wyniki_counts_coocc <- df_irf_sub %>%
  group_by(Gene, Nazwa_grupy) %>%
  summarise(n_mutowanych = n_distinct(PMF_ID), .groups = 'drop') %>%
  complete(Gene = geny_aktywne,
           Nazwa_grupy = nazwy_driverow,
           fill = list(n_mutowanych = 0))

# ======================================================================
# --- KROK 5: Test Fishera 4x2 z symulacją Monte Carlo ---
# ======================================================================
przeprowadz_fishera_coocc <- function(gene_name, data, counts_vec, group_names) {
  
  m_jak2 <- data %>% filter(Gene == gene_name & Nazwa_grupy == group_names[1]) %>% pull(n_mutowanych)
  m_calr <- data %>% filter(Gene == gene_name & Nazwa_grupy == group_names[2]) %>% pull(n_mutowanych)
  m_mpl  <- data %>% filter(Gene == gene_name & Nazwa_grupy == group_names[3]) %>% pull(n_mutowanych)
  m_tn   <- data %>% filter(Gene == gene_name & Nazwa_grupy == group_names[4]) %>% pull(n_mutowanych)
  
  m_jak2 <- ifelse(length(m_jak2) == 0, 0, m_jak2)
  m_calr <- ifelse(length(m_calr) == 0, 0, m_calr)
  m_mpl  <- ifelse(length(m_mpl) == 0, 0, m_mpl)
  m_tn   <- ifelse(length(m_tn) == 0, 0, m_tn)
  
  n_jak2 <- counts_vec[group_names[1]]
  n_calr <- counts_vec[group_names[2]]
  n_mpl  <- counts_vec[group_names[3]]
  n_tn   <- counts_vec[group_names[4]]
  
  # Tworzenie macierzy do testu (pomijamy grupy o liczności n=0, jeśli takie wystąpią)
  macierz_dane <- rbind(
    if(n_jak2 > 0) c(m_jak2, n_jak2 - m_jak2) else NULL,
    if(n_calr > 0) c(m_calr, n_calr - m_calr) else NULL,
    if(n_mpl  > 0) c(m_mpl,  n_mpl  - m_mpl)  else NULL,
    if(n_tn   > 0) c(m_tn,   n_tn   - m_tn)   else NULL
  )
  
  p_val <- NA
  if(!is.null(macierz_dane) && nrow(macierz_dane) >= 2) {
    test <- tryCatch(
      fisher.test(macierz_dane),
      error = function(e) fisher.test(macierz_dane, simulate.p.value = TRUE, B = 1e5)
    )
    p_val <- test$p.value
  }
  
  return(data.frame(
    Gen = gene_name,
    JAK2_n = m_jak2,
    JAK2_pct = ifelse(n_jak2 > 0, round((m_jak2 / n_jak2) * 100, 1), 0),
    CALR_n = m_calr,
    CALR_pct = ifelse(n_calr > 0, round((m_calr / n_calr) * 100, 1), 0),
    MPL_n = m_mpl,
    MPL_pct = ifelse(n_mpl > 0, round((m_mpl / n_mpl) * 100, 1), 0),
    TN_n = m_tn,
    TN_pct = ifelse(n_tn > 0, round((m_tn / n_tn) * 100, 1), 0),
    P_value = p_val
  ))
}

# ======================================================================
# --- KROK 6: Uruchomienie testów, korekta BH i formatowanie ---
# ======================================================================
results_coocc <- do.call(rbind, lapply(geny_aktywne, function(g) {
  przeprowadz_fishera_coocc(g, wyniki_counts_coocc, licznosci_irf2bpl, nazwy_driverow)
}))

# Korekta FDR
results_coocc$P_adj <- p.adjust(results_coocc$P_value, method = "BH")

results_coocc <- results_coocc %>%
  arrange(P_value) %>%
  mutate(
    P_value = formatC(P_value, format = "f", digits = 8, decimal.mark = ","),
    P_adj   = formatC(P_adj,   format = "f", digits = 8, decimal.mark = ",")
  ) %>%
  select(
    Gen, P_value, P_adj,
    JAK2_n, JAK2_pct,
    CALR_n, CALR_pct,
    MPL_n, MPL_pct,
    TN_n, TN_pct
  )

rownames(results_coocc) <- NULL

print(results_coocc)

write.csv(results_coocc, "C:/Users/wlito/OneDrive/Pulpit/Downloads/IRF2BPL_cooccurring_stats.csv", row.names = FALSE)

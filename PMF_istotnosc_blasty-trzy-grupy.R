library(dplyr)
library(tidyr)

# ======================================================================
# --- KROK 1: Wczytanie danych i rekodowanie do 3 grup ---
# ======================================================================
df <- read.csv("C:/Users/wlito/OneDrive/Pulpit/Downloads/PMF KL 09.2026/BLASTS/dane/3BLASTS_pie_new.csv", sep=",")

df <- df %>%
  mutate(
    Gene = trimws(as.character(Gene)),
    Nazwa_grupy = trimws(as.character(Nazwa_grupy)),
    Grupa_blasty3 = case_when(
      Nazwa_grupy == "0" ~ "0-9%",
      Nazwa_grupy %in% c("1", "2") ~ "10-20%",
      Nazwa_grupy == "3" ~ ">20%",
      TRUE ~ NA_character_
    )
  )

# Wektor nazw grup i ich liczności
nazwy_grup_3 <- c("0-9%", "10-20%", ">20%")
licznosci_grup_3 <- c("0-9%" = 51, "10-20%" = 13, ">20%" = 7)

geny_do_sprawdzenia <- c(
  'ASXL1', 'EZH2', 'ZMYM3', 'TET2', 'JAK2', 'MPL', 'CALR', 'C3', 'CFHR5', 'ACADS', 'BTD',
  'COQ2', 'REN', 'AARS2', 'SNORD118', 'PLEKHG2', 'RYR3', 'COL9A2', 'FMN2', 'LAMB3', 'RPGR',
  'SLC45A1', 'SLCO1B3', 'CDHR1', 'HMCN1', 'KIRREL2', 'IRF2BPL', 'IFIH1', 'RYR1', 'ABO', 'VPS13B',
  'KRT83', 'VWA3B', 'STAG2', 'CUX1', 'ATM', 'CHEK2', 'BRCA2', 'MYCN', 'APC2', 'VWF'
)

# ======================================================================
# --- KROK 2: Zliczanie unikalnych pacjentów w 3 grupach ---
# ======================================================================
wyniki_counts_3 <- df %>%
  filter(Gene %in% geny_do_sprawdzenia) %>%
  group_by(Gene, Grupa_blasty3) %>%
  summarise(n_mutowanych = n_distinct(PMF_ID), .groups = 'drop') %>%
  complete(Gene = geny_do_sprawdzenia,
           Grupa_blasty3 = nazwy_grup_3,
           fill = list(n_mutowanych = 0))

# ======================================================================
# --- KROK 3: Dokładny test Fishera 3x2 ---
# ======================================================================
przeprowadz_fishera_3grupy <- function(gene_name, data, counts_vec, group_names) {
  
  m_0_9   <- data %>% filter(Gene == gene_name & Grupa_blasty3 == group_names[1]) %>% pull(n_mutowanych)
  m_10_20 <- data %>% filter(Gene == gene_name & Grupa_blasty3 == group_names[2]) %>% pull(n_mutowanych)
  m_pow20 <- data %>% filter(Gene == gene_name & Grupa_blasty3 == group_names[3]) %>% pull(n_mutowanych)
  
  m_0_9   <- ifelse(length(m_0_9) == 0, 0, m_0_9)
  m_10_20 <- ifelse(length(m_10_20) == 0, 0, m_10_20)
  m_pow20 <- ifelse(length(m_pow20) == 0, 0, m_pow20)
  
  n_0_9   <- counts_vec[group_names[1]]
  n_10_20 <- counts_vec[group_names[2]]
  n_pow20 <- counts_vec[group_names[3]]
  
  # Macierz 3x2: wiersze = grupy blastów, kolumny = [mutacja_TAK, mutacja_NIE]
  tabela <- matrix(
    c(m_0_9,   n_0_9 - m_0_9,
      m_10_20, n_10_20 - m_10_20,
      m_pow20, n_pow20 - m_pow20),
    nrow = 3,
    byrow = TRUE
  )
  
  # Test Fishera z symulacją Monte Carlo w razie małych/zerowych pól w tabeli 3x2
  test <- tryCatch(
    fisher.test(tabela),
    error = function(e) fisher.test(tabela, simulate.p.value = TRUE, B = 1e5)
  )
  
  return(data.frame(
    Gen = gene_name,
    Blasty_0_9_n = m_0_9,
    Blasty_0_9_pct = round((m_0_9 / n_0_9) * 100, 1),
    Blasty_10_20_n = m_10_20,
    Blasty_10_20_pct = round((m_10_20 / n_10_20) * 100, 1),
    Blasty_pow20_n = m_pow20,
    Blasty_pow20_pct = round((m_pow20 / n_pow20) * 100, 1),
    P_value = test$p.value
  ))
}

# ======================================================================
# --- KROK 4: Uruchomienie testów i korekta BH ---
# ======================================================================
results_3g <- do.call(rbind, lapply(geny_do_sprawdzenia, function(g) {
  przeprowadz_fishera_3grupy(g, wyniki_counts_3, licznosci_grup_3, nazwy_grup_3)
}))

results_3g$P_adj <- p.adjust(results_3g$P_value, method = "BH")

results_3g <- results_3g %>%
  select(
    Gen, P_value, P_adj,
    Blasty_0_9_n, Blasty_0_9_pct,
    Blasty_10_20_n, Blasty_10_20_pct,
    Blasty_pow20_n, Blasty_pow20_pct
  ) %>%
  arrange(P_value)

# Resetowanie nazw wierszy do zwykłej numeracji 1, 2, 3...
rownames(results_3g) <- NULL

print(results_3g)


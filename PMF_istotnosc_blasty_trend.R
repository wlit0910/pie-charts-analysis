library(dplyr)
library(tidyr)

# ======================================================================
# --- KROK 1: Wczytanie i przygotowanie danych ---
# ======================================================================
df <- read.csv("C:/Users/wlito/OneDrive/Pulpit/Downloads/PMF KL 09.2026/BLASTS/dane/3BLASTS_pie_new.csv", sep=",")

df <- df %>%
  mutate(
    Gene = trimws(as.character(Gene)),
    Nazwa_grupy = trimws(as.character(Nazwa_grupy))
  )

nazwy_grup <- c("0", "1", "2", "3")
licznosci_grup <- c("0" = 51, "1" = 6, "2" = 7, "3" = 7)

geny_do_sprawdzenia <- c(
  'ASXL1', 'EZH2', 'ZMYM3', 'TET2', 'JAK2', 'MPL', 'CALR', 'C3', 'CFHR5', 'ACADS', 'BTD',
  'COQ2', 'REN', 'AARS2', 'SNORD118', 'PLEKHG2', 'RYR3', 'COL9A2', 'FMN2', 'LAMB3', 'RPGR',
  'SLC45A1', 'SLCO1B3', 'CDHR1', 'HMCN1', 'KIRREL2', 'IRF2BPL', 'IFIH1', 'RYR1', 'ABO', 'VPS13B',
  'KRT83', 'VWA3B', 'STAG2', 'CUX1', 'ATM', 'CHEK2', 'BRCA2', 'MYCN', 'APC2', 'VWF'
)

# ======================================================================
# --- KROK 2: Zliczanie unikalnych pacjentów z mutacją per grupa ---
# ======================================================================
wyniki_counts <- df %>%
  filter(Gene %in% geny_do_sprawdzenia) %>%
  group_by(Gene, Nazwa_grupy) %>%
  summarise(n_mutowanych = n_distinct(PMF_ID), .groups = 'drop') %>%
  complete(Gene = geny_do_sprawdzenia,
           Nazwa_grupy = nazwy_grup,
           fill = list(n_mutowanych = 0))

# ======================================================================
# --- KROK 3: Funkcja wykonująca test trendu Cochrana-Armitage'a ---
# ======================================================================
przeprowadz_trend_test <- function(gene_name, data, counts_vec, group_names) {
  
  m0 <- data %>% filter(Gene == gene_name & Nazwa_grupy == group_names[1]) %>% pull(n_mutowanych)
  m1 <- data %>% filter(Gene == gene_name & Nazwa_grupy == group_names[2]) %>% pull(n_mutowanych)
  m2 <- data %>% filter(Gene == gene_name & Nazwa_grupy == group_names[3]) %>% pull(n_mutowanych)
  m3 <- data %>% filter(Gene == gene_name & Nazwa_grupy == group_names[4]) %>% pull(n_mutowanych)
  
  m0 <- ifelse(length(m0) == 0, 0, m0)
  m1 <- ifelse(length(m1) == 0, 0, m1)
  m2 <- ifelse(length(m2) == 0, 0, m2)
  m3 <- ifelse(length(m3) == 0, 0, m3)
  
  x_mutated <- c(m0, m1, m2, m3)
  n_total <- c(counts_vec[group_names[1]], counts_vec[group_names[2]], counts_vec[group_names[3]], counts_vec[group_names[4]])
  
  # Jeśli brak jakiejkolwiek mutacji we wszystkich 4 grupach, test zwraca NA
  if (sum(x_mutated) == 0) {
    p_val <- NA
  } else {
    # prop.trend.test sprawdza trend liniowy proporcji przy założeniu kolejnych wag (0, 1, 2, 3)
    test <- prop.trend.test(x = x_mutated, n = n_total, score = c(0, 1, 2, 3))
    p_val <- test$p.value
  }
  
  return(data.frame(
    Gen = gene_name,
    Blasty_0_n = m0,
    Blasty_0_pct = round((m0 / n_total[1]) * 100, 1),
    Blasty_1_n = m1,
    Blasty_1_pct = round((m1 / n_total[2]) * 100, 1),
    Blasty_2_n = m2,
    Blasty_2_pct = round((m2 / n_total[3]) * 100, 1),
    Blasty_3_n = m3,
    Blasty_3_pct = round((m3 / n_total[4]) * 100, 1),
    P_value_trend = p_val
  ))
}

# ======================================================================
# --- KROK 4: Zestawienie i korekta Benjamini-Hochberg ---
# ======================================================================
wyniki_trend <- do.call(rbind, lapply(geny_do_sprawdzenia, function(g) {
  przeprowadz_trend_test(g, wyniki_counts, licznosci_grup, nazwy_grup)
}))

wyniki_trend$P_adj_trend <- p.adjust(wyniki_trend$P_value_trend, method = "BH")

wyniki_trend <- wyniki_trend %>%
  select(
    Gen, P_value_trend, P_adj_trend,
    Blasty_0_n, Blasty_0_pct,
    Blasty_1_n, Blasty_1_pct,
    Blasty_2_n, Blasty_2_pct,
    Blasty_3_n, Blasty_3_pct
  ) %>%
  arrange(P_value_trend)

print(wyniki_trend)

library(dplyr)
library(tidyr)

df <- read.csv("C:/Users/wlito/OneDrive/Pulpit/Downloads/PMF KL 09.2026/BLASTS/dane/3BLASTS_pie_new.csv", sep=",")
# usuwanie ukrytych spacji 
df <- df %>%
  mutate(
    Gene = trimws(as.character(Gene)),
    Nazwa_grupy = trimws(as.character(Nazwa_grupy))
  )

# DIAGNOSTYKA: Zobaczmy jakie grupy i geny R widzi w pliku
print("Znalezione grupy w pliku:")
print(unique(df$Nazwa_grupy))

print("Czy MPL jest w ogóle w pliku?")
print("MPL" %in% df$Gene)

# [ZMIANA 1]: Zdefiniowano wektory nazw grup oraz ich liczności pacjentów
nazwy_grup <- c("0", "1", "2", "3")
licznosci_grup <- c("0" = 51, "1" = 6, "2" = 7, "3" = 7)

geny_do_sprawdzenia <- c(
  'ASXL1', 'EZH2', 'ZMYM3','TET2','JAK2','MPL','CALR','C3','CFHR5','ACADS','BTD',
  'COQ2','REN','AARS2','SNORD118','PLEKHG2','RYR3','COL9A2','FMN2','LAMB3','RPGR',
  'SLC45A1','SLCO1B3','CDHR1','HMCN1','KIRREL2','IRF2BPL','IFIH1','RYR1','ABO','VPS13B',
  'KRT83','VWA3B','STAG2','CUX1','ATM','CHEK2','BRCA2','MYCN','APC2','VWF'
)

# ======================================================================
# --- KROK 3: Zliczanie mutacji per gen i grupa ---
# ======================================================================
wyniki_counts <- df %>%
  filter(Gene %in% geny_do_sprawdzenia) %>%
  group_by(Gene, Nazwa_grupy) %>%
  summarise(n_mutowanych = n_distinct(PMF_ID), .groups = 'drop') %>%
  complete(Gene = geny_do_sprawdzenia, 
           Nazwa_grupy = nazwy_grup, 
           fill = list(n_mutowanych = 0))

# ======================================================================
# --- KROK 4: Dokładny test Fishera dla 4 grup (tabela 4x2) ---
# ======================================================================
# [ZMIANA 2]: Funkcja przyjmuje teraz 4 grupy, buduje tabelę 4x2 i wylicza procenty dla grup 0, 1, 2, 3
przeprowadz_fishera_4grupy <- function(gene_name, data, counts_vec, group_names) {
  
  # Pobranie liczby mutacji dla każdej z 4 grup blastów
  m0 <- data %>% filter(Gene == gene_name & Nazwa_grupy == group_names[1]) %>% pull(n_mutowanych)
  m1 <- data %>% filter(Gene == gene_name & Nazwa_grupy == group_names[2]) %>% pull(n_mutowanych)
  m2 <- data %>% filter(Gene == gene_name & Nazwa_grupy == group_names[3]) %>% pull(n_mutowanych)
  m3 <- data %>% filter(Gene == gene_name & Nazwa_grupy == group_names[4]) %>% pull(n_mutowanych)
  
  m0 <- ifelse(length(m0) == 0, 0, m0)
  m1 <- ifelse(length(m1) == 0, 0, m1)
  m2 <- ifelse(length(m2) == 0, 0, m2)
  m3 <- ifelse(length(m3) == 0, 0, m3)
  
  n0 <- counts_vec[group_names[1]]
  n1 <- counts_vec[group_names[2]]
  n2 <- counts_vec[group_names[3]]
  n3 <- counts_vec[group_names[4]]
  
  # Macierz 4 wiersze (grupy blastów) x 2 kolumny (mutacja: TAK / NIE)
  tabela <- matrix(
    c(m0, n0 - m0,
      m1, n1 - m1,
      m2, n2 - m2,
      m3, n3 - m3),
    nrow = 4,
    byrow = TRUE
  )
  
  # [ZMIANA 3]: simulate.p.value = TRUE zabezpiecza przed błędem braku pamięci (przestrzeni roboczej)
  # w test.fisher przy tabelach większych niż 2x2 z zerami
  test <- tryCatch(
    fisher.test(tabela),
    error = function(e) fisher.test(tabela, simulate.p.value = TRUE, B = 1e5)
  )
  
  # Zwracamy pełne zestawienie n i % dla wszystkich 4 grup
  return(data.frame(
    Gen = gene_name,
    Blasty_0_n = m0,
    Blasty_0_pct = round((m0 / n0) * 100, 1),
    Blasty_1_n = m1,
    Blasty_1_pct = round((m1 / n1) * 100, 1),
    Blasty_2_n = m2,
    Blasty_2_pct = round((m2 / n2) * 100, 1),
    Blasty_3_n = m3,
    Blasty_3_pct = round((m3 / n3) * 100, 1),
    P_value = test$p.value
  ))
}

# ======================================================================
# --- KROK 5: Uruchomienie testów i korekta wielokrotnego testowania ---
# ======================================================================
# [ZMIANA 4]: Wywołanie zaktualizowanej funkcji z poprawnymi argumentami
results <- do.call(rbind, lapply(geny_do_sprawdzenia, function(g) {
  przeprowadz_fishera_4grupy(g, wyniki_counts, licznosci_grup, nazwy_grup)
}))

# Dodanie P_adj metodą Benjamini-Hochberg (FDR)
results$P_adj <- p.adjust(results$P_value, method = "BH")

# [ZMIANA 5]: Uporządkowanie kolumn dopasowane do 4 grup blastów
results <- results %>%
  select(
    Gen, 
    P_value, P_adj,
    Blasty_0_n, Blasty_0_pct,
    Blasty_1_n, Blasty_1_pct,
    Blasty_2_n, Blasty_2_pct,
    Blasty_3_n, Blasty_3_pct
  ) %>%
  arrange(P_value)

print(results)

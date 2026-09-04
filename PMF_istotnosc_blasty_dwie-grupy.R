library(dplyr)
library(tidyr)

# ======================================================================
# --- KROK 1: Wczytanie danych i rekodowanie grup ---
# ======================================================================
df <- read.csv("C:/Users/wlito/OneDrive/Pulpit/Downloads/PMF KL 09.2026/BLASTS/dane/3BLASTS_pie_new.csv", sep=",")

# Przypisanie 0 do "0", a wartości 1, 2, 3 do "pow_0"
df <- df %>%
  mutate(
    Gene = trimws(as.character(Gene)),
    Nazwa_grupy = trimws(as.character(Nazwa_grupy)),
    Grupa_binarna = ifelse(Nazwa_grupy == "0", "0", "pow_0")
  )

n_0 <- 51
n_pow_0 <- 20  # 6 + 7 + 7

geny_do_sprawdzenia <- c(
  'ASXL1', 'EZH2', 'ZMYM3', 'TET2', 'JAK2', 'MPL', 'CALR', 'C3', 'CFHR5', 'ACADS', 'BTD',
  'COQ2', 'REN', 'AARS2', 'SNORD118', 'PLEKHG2', 'RYR3', 'COL9A2', 'FMN2', 'LAMB3', 'RPGR',
  'SLC45A1', 'SLCO1B3', 'CDHR1', 'HMCN1', 'KIRREL2', 'IRF2BPL', 'IFIH1', 'RYR1', 'ABO', 'VPS13B',
  'KRT83', 'VWA3B', 'STAG2', 'CUX1', 'ATM', 'CHEK2', 'BRCA2', 'MYCN', 'APC2', 'VWF'
)

# ======================================================================
# --- KROK 2: Zliczanie unikalnych pacjentów w układzie 2 grup ---
# ======================================================================
wyniki_binarne <- df %>%
  filter(Gene %in% geny_do_sprawdzenia) %>%
  group_by(Gene, Grupa_binarna) %>%
  summarise(n_mutowanych = n_distinct(PMF_ID), .groups = 'drop') %>%
  complete(Gene = geny_do_sprawdzenia,
           Grupa_binarna = c("0", "pow_0"),
           fill = list(n_mutowanych = 0))

# ======================================================================
# --- KROK 3: Funkcja dla testu Fishera 2x2 z Odds Ratio ---
# ======================================================================
przeprowadz_fishera_2x2 <- function(gene_name, data, n_g0, n_gpow) {
  
  m0 <- data %>% filter(Gene == gene_name & Grupa_binarna == "0") %>% pull(n_mutowanych)
  mpow <- data %>% filter(Gene == gene_name & Grupa_binarna == "pow_0") %>% pull(n_mutowanych)
  
  m0 <- ifelse(length(m0) == 0, 0, m0)
  mpow <- ifelse(length(mpow) == 0, 0, mpow)
  
  # Tabela kontyngencji 2x2:
  #            Mutacja_TAK       Mutacja_NIE
  # Grupa 0:       m0             n_g0 - m0
  # Grupa pow_0:   mpow           n_gpow - mpow
  tabela <- matrix(
    c(m0, n_g0 - m0,
      mpow, n_gpow - mpow),
    nrow = 2,
    byrow = TRUE
  )
  
  test <- fisher.test(tabela)
  
  return(data.frame(
    Gen = gene_name,
    Blasty_0_n = m0,
    Blasty_0_pct = round((m0 / n_g0) * 100, 1),
    Blasty_pow0_n = mpow,
    Blasty_pow0_pct = round((mpow / n_gpow) * 100, 1),
    #Odds_Ratio = round(test$estimate, 2),
    P_value = test$p.value
  ))
}

# ======================================================================
# --- KROK 4: Zestawienie wyników i korekta wielokrotnego testowania ---
# ======================================================================
wyniki_2x2 <- do.call(rbind, lapply(geny_do_sprawdzenia, function(g) {
  przeprowadz_fishera_2x2(g, wyniki_binarne, n_0, n_pow_0)
}))

wyniki_2x2$P_adj <- p.adjust(wyniki_2x2$P_value, method = "BH")

wyniki_2x2 <- wyniki_2x2 %>%
  select(
    Gen, P_value, P_adj, #Odds_Ratio
    Blasty_0_n, Blasty_0_pct,
    Blasty_pow0_n, Blasty_pow0_pct
  ) %>%
  arrange(P_value)

print(wyniki_2x2)

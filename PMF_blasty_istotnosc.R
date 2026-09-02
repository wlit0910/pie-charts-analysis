library(dplyr)
library(tidyr)

options(scipen = 999) # Wyłączenie notacji naukowej

# --- KROK 1: Wczytanie i czyszczenie danych ---
df <- read.csv("C:/Users/wlito/OneDrive/Pulpit/Downloads/Wykresy_kolowe_wersja2/Wykresy kołowe driver - wersja 2/A_Pie-BLASTS_3gr.csv", sep="\t")

df <- df %>%
  mutate(
    Gene = trimws(as.character(Gene)),
    Nazwa_grupy = trimws(as.character(Nazwa_grupy))
  )

# DIAGNOSTYKA: Zobaczmy, co R widzi w pliku
print("Znalezione grupy w pliku:")
print(unique(df$Nazwa_grupy))

# --- KROK 2: Definicja parametrów ---
# UWAGA: Upewnij się, że nazwy poniżej są IDEALNIE takie same jak te z wydruku diagnostyki!
nazwa_0_9 <- "Grupa_0"  
nazwa_10_20 <- "Grupa_1_2"  
nazwa_20 <- "Grupa_3"  

n_0_9 <- 52  
n_10_20 <- 15  
n_20 <- 7

geny_do_sprawdzenia <- c("ACADS", "ASXL1", "BTD", "CFHR5", "COQ2", "COL9A2", "EZH2", 
                         "FMN2", "LAMB3", "PLEKHG2", "REN", "RPGR", "RYR3", "SLCO1B3", 
                         "SLC45A1", "SNORD118", "ZMYM3","JAK2","CALR","MPL")

# --- KROK 3: Liczenie wystąpień ---
wyniki_counts <- df %>%
  filter(Gene %in% geny_do_sprawdzenia) %>%
  group_by(Gene, Nazwa_grupy) %>%
  summarise(n_mutowanych = n_distinct(PMF_ID), .groups = 'drop') %>%
  complete(Gene = geny_do_sprawdzenia, 
           Nazwa_grupy = c(nazwa_0_9, nazwa_10_20, nazwa_20), 
           fill = list(n_mutowanych = 0))

# --- KROK 4: Funkcja testująca (Poprawiona na 3 grupy) ---
przeprowadz_fishera_3_grupy <- function(gene_name, data) {
  m_0_9   <- data %>% filter(Gene == gene_name & Nazwa_grupy == nazwa_0_9) %>% pull(n_mutowanych)
  m_10_20 <- data %>% filter(Gene == gene_name & Nazwa_grupy == nazwa_10_20) %>% pull(n_mutowanych)
  m_20    <- data %>% filter(Gene == gene_name & Nazwa_grupy == nazwa_20) %>% pull(n_mutowanych)
  
  # Zabezpieczenie przed brakiem dopasowania nazwy grupy
  if(length(m_0_9) == 0) m_0_9 <- 0
  if(length(m_10_20) == 0) m_10_20 <- 0
  if(length(m_20) == 0) m_20 <- 0
  
  # Tabela 3x2 (Grupy x Status mutacji) - Zmiana nrow na 3!
  tabela <- matrix(c(
    m_0_9,   n_0_9 - m_0_9,
    m_10_20, n_10_20 - m_10_20,
    m_20,    n_20 - m_20
  ), nrow = 3, byrow = TRUE)
  
  # Test Fishera
  test <- fisher.test(tabela)
  
  return(data.frame(
    Gen = gene_name,
    n_0_9 = m_0_9,
    n_10_20 = m_10_20,
    n_20 = m_20,
    n_0_9_proc = round((m_0_9/n_0_9)*100, 1),
    n_10_20_proc = round((m_10_20/n_10_20)*100, 1),
    n_20_proc = round((m_20/n_20)*100, 1),
    P_value = test$p.value
  ))
}

# --- KROK 5: Uruchomienie, korekta BH i formatowanie ---
results_3gr <- do.call(rbind, lapply(geny_do_sprawdzenia, function(g) {
  przeprowadz_fishera_3_grupy(g, wyniki_counts)
}))

# Korekta na wielokrotne testowanie
results_3gr$P_adj <- p.adjust(results_3gr$P_value, method = "BH")

# Sortowanie i zaokrąglenie p-value dla czytelności
final_results_3gr <- results_3gr %>%
  mutate(
    P_value = round(P_value, 4),
    P_adj = round(P_adj, 4)
  ) %>%
  select(Gen, n_0_9, n_10_20, n_20, P_value, P_adj, n_0_9_proc, n_10_20_proc, n_20_proc) %>%
  arrange(P_value) 

# Wyświetlenie wyniku w konsoli
print(final_results_3gr)
library(dplyr)
library(tidyr)

df <- read.csv("C:/Users/wlito/OneDrive/Pulpit/PIE CHARTS FINAL/cyto_mielo.csv", sep=",")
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

# --- KROK 2: Definicja parametrów ---
# TUTAJ WPISZ DOKŁADNIE TO, CO WYŚWIETLIŁO SIĘ W DIAGNOSTYCE POWYŻEJ
nazwa_mielo <- "Grupa_NIE" 
nazwa_cyto <- "Grupa_TAK" # <--- ZMIEŃ TO!

n_mielo <- 18  # Liczba pacjentów w grupie o profilu mieloproliferacyjnym
n_cyto <- 32  # Liczba pacjentów w grupie o profilu cytopenicznym

geny_do_sprawdzenia <- c("EZH2","CFHR5","FMN2","SNORD118","JAK2",
                         "ASXL1","RPGR","SLCO1B3","MPL","COQ2","RYR3",
                         "REN","CALR","BTD","COL9A2","PLEKHG2","SLC45A1",
                         "ACADS","LAMB3","ZMYM3")


# --- KROK 3: Liczenie i testowanie ---
wyniki_counts <- df %>%
  filter(Gene %in% geny_do_sprawdzenia) %>%
  group_by(Gene, Nazwa_grupy) %>%
  summarise(n_mutowanych = n_distinct(PMF_ID), .groups = 'drop') %>%
  complete(Gene = geny_do_sprawdzenia, 
           Nazwa_grupy = c(nazwa_mielo, nazwa_cyto), 
           fill = list(n_mutowanych = 0))

# --- POPRAWIONA FUNKCJA (Z PROCENTAMI) ---
# 1. Poprawiona funkcja z Twoją kolejnością kolumn
przeprowadz_fishera <- function(gene_name, data, n1, n2, g1_name, g2_name) {
  m1 <- data %>% filter(Gene == gene_name & Nazwa_grupy == g1_name) %>% pull(n_mutowanych)
  m2 <- data %>% filter(Gene == gene_name & Nazwa_grupy == g2_name) %>% pull(n_mutowanych)
  
  if(length(m1) == 0) m1 <- 0
  if(length(m2) == 0) m2 <- 0
  
  tabela <- matrix(c(m1, n1 - m1, m2, n2 - m2), nrow = 2, byrow = TRUE)
  test <- fisher.test(tabela)
  
  # Twoja kolejność:
  return(data.frame(
    Gen = gene_name,
    Mielo_n = m1,
    Cyto_n = m2,
    P_value = test$p.value,
    Mielo_procent = round((m1 / n1) * 100, 1),
    Cyto_procent = round((m2 / n2) * 100, 1)
  ))
}

# 2. Uruchomienie testów
results <- do.call(rbind, lapply(geny_do_sprawdzenia, function(g) {
  przeprowadz_fishera(g, wyniki_counts, n_mielo, n_cyto, nazwa_mielo, nazwa_cyto)
}))

# 3. Dodanie korekty P_adj i ostateczne ułożenie kolumn
results$P_adj <- p.adjust(results$P_value, method = "BH")

# Opcjonalnie: Przesunięcie P_adj zaraz za P_value dla wygody
results <- results %>% 
  select(Gen, Mielo_n, Cyto_n, P_value, P_adj, Mielo_procent, Cyto_procent) %>%
  arrange(P_value)

# Wyświetlenie
print(results)
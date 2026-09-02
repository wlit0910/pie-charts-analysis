# 1. Biblioteki
library(dplyr)
library(tidyr)

# 2. Parametry (takie same jak poprzednio)
n_mlodzi <- 20
n_starsi <- 54
geny_do_sprawdzenia <- c("DNMT3A", "TET2", "ASXL1", "U2AF1", "SRSF2", 
                         "SF3B1", "TP53", "PPM1D", "JAK2", "MPL", "CALR")
df <- read.csv("C:/Users/wlito/OneDrive/Pulpit/Downloads/Wykresy_kolowe_PMF_poprawione/Wykresy kołowe PMF/AGE GROUP/AGE 50 I POWYZEJ/A_Pie-AGE50.csv", sep=",")
# Czyścimy dane z ukrytych spacji i ujednolicamy wielkość liter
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
nazwa_mlodzi <- "Grupa_50" 
nazwa_starsi <- "Grupa_50pow" # <--- ZMIEŃ TO!

n_mlodzi <- 20
n_starsi <- 54

geny_do_sprawdzenia <- c("DNMT3A", "TET2", "ASXL1", "U2AF1", "SRSF2", 
                         "SF3B1", "TP53", "PPM1D", "JAK2", "MPL", "CALR")

# --- KROK 3: Liczenie i testowanie ---
wyniki_counts <- df %>%
  filter(Gene %in% geny_do_sprawdzenia) %>%
  group_by(Gene, Nazwa_grupy) %>%
  summarise(n_mutowanych = n_distinct(PMF_ID), .groups = 'drop') %>%
  complete(Gene = geny_do_sprawdzenia, 
           Nazwa_grupy = c(nazwa_mlodzi, nazwa_starsi), 
           fill = list(n_mutowanych = 0))

# 4. Funkcja wykonująca test Chi-kwadrat
przeprowadz_chi2 <- function(gene_name, data, n1, n2) {
  m1 <- data %>% filter(Gene == gene_name & Nazwa_grupy == "Grupa_50") %>% pull(n_mutowanych)
  if(length(m1) == 0) m1 <- 0
  
  m2 <- data %>% filter(Gene == gene_name & Nazwa_grupy == "Grupa_starsza") %>% pull(n_mutowanych)
  if(length(m2) == 0) m2 <- 0
  
  # Tworzymy tabelę kontyngencji 2x2
  tabela <- matrix(c(m1, n1 - m1, m2, n2 - m2), nrow = 2, byrow = TRUE)
  
  # Wykonujemy test Chi-kwadrat z poprawką Yatesa (correct = TRUE)
  # suppressWarnings używamy, bo przy małych liczbach R ostrzega o 'asymptotycznej poprawności'
  test <- suppressWarnings(chisq.test(tabela, correct = TRUE))
  
  return(data.frame(
    Gen = gene_name,
    Mut_le50 = m1,
    Proc_le50 = round(m1/n1 * 100, 2),
    Mut_gt50 = m2,
    Proc_gt50 = round(m2/n2 * 100, 2),
    Chi2_stat = round(test$statistic, 3),
    P_value = test$p.value
  ))
}

# 5. Uruchomienie testów i korekta p-value
final_results_chi2 <- do.call(rbind, lapply(geny_do_sprawdzenia, function(g) {
  przeprowadz_chi2(g, wyniki_counts, n_mlodzi, n_starsi)
}))

final_results_chi2$P_adj <- p.adjust(final_results_chi2$P_value, method = "BH")

# 6. Wynik końcowy
final_results_chi2 <- final_results_chi2 %>% arrange(P_value)
print(final_results_chi2)
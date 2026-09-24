library(dplyr)
library(tidyr)

# ======================================================================
# --- KROK 1: Wczytanie i oczyszczenie danych ---
# ======================================================================
df <- read.csv("C:/Users/wlito/OneDrive/Pulpit/Downloads/PMF KL 09.2026/AGE/dane/3AGE50_pie_new.csv", sep=",")

df <- df %>%
  mutate(
    Gene = trimws(as.character(Gene)),
    Nazwa_grupy = trimws(as.character(Nazwa_grupy))
  )

# ======================================================================
# --- KROK 2: Definicja parametrów grup pacjentów ---
# ======================================================================
nazwa_mlodsi <- "<=50" 
nazwa_starsi <- ">50" 

n_mlodsi <- 18  
n_starsi <- 53  

# ======================================================================
# --- KROK 3: Słownik kategorii funkcjonalnych z połączeniem transkrypcji ---
# ======================================================================
kategorie_map <- c(
  # Chromatin & Epigenetics
  'ASXL1'    = 'Chromatin modification',
  'EZH2'     = 'Chromatin modification',
  'ZMYM3'    = 'Chromatin modification',
  'TET2'     = 'DNA methylation',
  
  # Signaling
  'JAK2'     = 'Signaling',
  'MPL'      = 'Signaling',
  'CALR'     = 'Signaling',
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
  
  # [POŁĄCZENIE ZGODNIE Z SUGESTIĄ]: Transcription Factor + Transcription / DNA Repair / Transport
  'IRF2BPL'  = 'Transcription & DNA Repair / Transport',
  'STAG2'    = 'Transcription & DNA Repair / Transport',
  'CUX1'     = 'Transcription & DNA Repair / Transport',
  'MYCN'     = 'Transcription & DNA Repair / Transport',
  'VWA3B'    = 'Transcription & DNA Repair / Transport',
  'ATM'      = 'Transcription & DNA Repair / Transport',
  'CHEK2'    = 'Transcription & DNA Repair / Transport',
  'BRCA2'    = 'Transcription & DNA Repair / Transport'
)

# Przypisanie kategorii do wierszy w pliku
df_kat <- df %>%
  filter(Gene %in% names(kategorie_map)) %>%
  mutate(Kategoria = unname(kategorie_map[Gene])) %>%
  filter(Nazwa_grupy %in% c(nazwa_mlodsi, nazwa_starsi))

write.csv(as.data.frame(df_kat), file = file.path("C:/Users/wlito/OneDrive/Pulpit/Downloads", "funkcje_istotnosc_AGE50.csv"))
# Wszystkie unikalne kategorie zdefiniowane w słowniku
wszystkie_kategorie <- unique(unname(kategorie_map))

# ======================================================================
# --- KROK 4: Filtrowanie kategorii o zerowej częstości w kohorcie ---
# ======================================================================
# Sprawdzamy, które kategorie mają chociaż 1 pacjenta z mutacją w badanych grupach
kategorie_aktywne <- intersect(wszystkie_kategorie, unique(df_kat$Kategoria))
kategorie_wykluczone <- setdiff(wszystkie_kategorie, kategorie_aktywne)

print("------------------------------------------------------------")
print(paste("Liczba wszystkich kategorii funkcjonalnych:", length(wszystkie_kategorie)))
print(paste("Liczba kategorii obecnych w badanych grupach:", length(kategorie_aktywne)))
if(length(kategorie_wykluczone) > 0) {
  print("Kategorie o zerowej częstości (wykluczone z testowania):")
  print(kategorie_wykluczone)
}
print("------------------------------------------------------------")

# ======================================================================
# --- KROK 5: Zliczanie UNIKALNYCH pacjentów per kategoria i grupa ---
# ======================================================================
# WAŻNE: Liczymy n_distinct(PMF_ID), więc pacjent posiadający np. 2 mutacje
# w genach ATM i BRCA2 jest liczony w grupie 'Transcription & DNA Repair' jako 1!
wyniki_counts_kat <- df_kat %>%
  filter(Kategoria %in% kategorie_aktywne) %>%
  group_by(Kategoria, Nazwa_grupy) %>%
  summarise(n_mutowanych = n_distinct(PMF_ID), .groups = 'drop') %>%
  complete(Kategoria = kategorie_aktywne,
           Nazwa_grupy = c(nazwa_mlodsi, nazwa_starsi),
           fill = list(n_mutowanych = 0))

# ======================================================================
# --- KROK 6: Funkcja testu Fishera 2x2 dla kategorii funkcjonalnej ---
# ======================================================================
przeprowadz_fishera_kat <- function(kat_name, data, n1, n2, g1_name, g2_name) {
  m1 <- data %>% filter(Kategoria == kat_name & Nazwa_grupy == g1_name) %>% pull(n_mutowanych)
  m2 <- data %>% filter(Kategoria == kat_name & Nazwa_grupy == g2_name) %>% pull(n_mutowanych)
  
  m1 <- ifelse(length(m1) == 0, 0, m1)
  m2 <- ifelse(length(m2) == 0, 0, m2)
  
  tabela <- matrix(c(m1, n1 - m1, m2, n2 - m2), nrow = 2, byrow = TRUE)
  test <- fisher.test(tabela)
  
  return(data.frame(
    Kategoria_funkcjonalna = kat_name,
    Mlodsi_n = m1,
    Mlodsi_procent = round((m1 / n1) * 100, 1),
    Starsi_n = m2,
    Starsi_procent = round((m2 / n2) * 100, 1),
    P_value = test$p.value
  ))
}

# ======================================================================
# --- KROK 7: Uruchomienie testów, korekta BH i formatowanie ---
# ======================================================================
results_kat <- do.call(rbind, lapply(kategorie_aktywne, function(k) {
  przeprowadz_fishera_kat(k, wyniki_counts_kat, n_mlodsi, n_starsi, nazwa_mlodsi, nazwa_starsi)
}))

# Korekta FDR na znacznie mniejszej liczbie testów
results_kat$P_adj <- p.adjust(results_kat$P_value, method = "BH")

# Sortowanie po P_value
results_kat <- results_kat %>%
  arrange(P_value)

# Formatowanie bez notacji wykładniczej z polskim przecinkiem
results_kat <- results_kat %>%
  mutate(
    P_value = formatC(P_value, format = "f", digits = 8, decimal.mark = ","),
    P_adj   = formatC(P_adj,   format = "f", digits = 8, decimal.mark = ",")
  ) %>%
  select(
    Kategoria_funkcjonalna, P_value, P_adj,
    Mlodsi_n, Mlodsi_procent,
    Starsi_n, Starsi_procent
  )

rownames(results_kat) <- NULL

print(results_kat)

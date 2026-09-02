import pandas as pd

#               WAZNA INFORMACJA - zobacz liste genow po filtrowaniu na wyjsciu ze skryptu 3opt_pie-groups_LIST_filters....

# ======================================================================
# --- LISTA GENÓW ODRZUCONYCH (SZUM SEKWENCJONOWANIA / ARTEFAKTY / MONOGENOWE) ---
# ======================================================================
# Poniższe geny z listy 66 wariantów zostały wykluczone z analizy:
# - Strukturalne giganty i cytoszkielet (artefakty długości CDS/WES):
#     'TTN', 'NEB', 'DNAH2', 'DNAH9', 'ADGRV1', 'CDH23', 'PCDH15', 'FBN2', 'FN1',
#     'CEP290', 'FSIP2', 'TPR', 'SPTB'
# - Geny chorób metabolicznych i monogenowych (brak związku z klonalną hematopoezą w PMF):
#     'CFTR', 'PAH', 'ATP7B', 'HTT', 'SPG7', 'APOB', 'ABCA4', 'GJB2', 'PISD'
# - Pozostały szum populacyjny / polimorficzny / transport nabłonkowy:
#     'WNK1', 'TECTA', 'TENM3', 'TSHZ1', 'ZNF462', 'ROR2', 'SYNJ1', 'ATG7', 'PNPLA1'

# ======================================================================
# --- BIAŁA LISTA GENÓW (DOZWOLONE W ANALIZIE PMF) ---
# ======================================================================
# 1. Geny z Twojej dotychczasowej analizy:
#    'ASXL1', 'EZH2', 'ZMYM3'      -> Chromatin modification
#    'TET2'                        -> DNA methylation
#    'JAK2', 'MPL', 'CALR'         -> Signaling (Główne Drivery MPN)
#    'C3', 'CFHR5', 'IFIH1'        -> Immune Response
#    'ACADS', 'BTD', 'COQ2', 'REN' -> Metabolism & Enzymes
#    'ABO'                         -> Metabolism & Enzymes
#    'AARS2', 'SNORD118'           -> RNA Processing & Translation
#    'PLEKHG2', 'RPGR'             -> Signaling
#    'RYR1', 'RYR3'                -> Calcium Channel; Signaling
#    'COL9A2'                      -> Structural
#    'FMN2'                        -> Cytoskeleton Organization
#    'LAMB3', 'KIRREL2'            -> Cell Adhesion & ECM
#    'CDHR1'                       -> Adhesion; Calcium Ion Binding
#    'HMCN1'                       -> Adhesion; ECM; Calcium Ion Binding
#    'SLC45A1', 'SLCO1B3'          -> Transport
#    'IRF2BPL'                     -> Transcription Factor
#    'VPS13B'                      -> Protein Trafficking
#    'KRT83'                       -> Structural / Cytoskeleton
#    'VWA3B'                       -> Transcription / DNA Repair / Transport
#
# 2. Dodatkowe geny z whitelist PMF (nowotwory mieloproliferacyjne):
#    'STAG2'                       -> Cohesin Complex / Myeloid Transcription
#    'CUX1'                        -> Myeloid Transcription Factor
#    'ATM', 'CHEK2', 'BRCA2'       -> DNA Damage Response (DDR) / DNA Repair
#    'MYCN'                        -> Oncogene / Transcription Factor
#    'APC2'                        -> Signaling (Wnt Pathway)
#    'VWF'                         -> Hemostasis & Thrombosis Signaling

whitelist_genes = {
    # Dotychczasowe geny (stare z listy na Colabie)
    'ASXL1', 'EZH2', 'ZMYM3', 'TET2', 'JAK2', 'MPL', 'CALR',
    'C3', 'CFHR5', 'ACADS', 'BTD', 'COQ2', 'REN', 'AARS2',
    'SNORD118', 'PLEKHG2', 'RYR3', 'COL9A2', 'FMN2', 'LAMB3',
    'RPGR', 'SLC45A1', 'SLCO1B3', 'CDHR1', 'HMCN1', 'KIRREL2',
    'IRF2BPL', 'IFIH1', 'RYR1', 'ABO', 'VPS13B', 'KRT83', 'VWA3B',
  
    # Dodatkowe geny PMF / mieloidalne (nowe, pojawily sie)
    'STAG2', 'CUX1', 'ATM', 'CHEK2', 'BRCA2', 'MYCN', 'APC2', 'VWF'
}

# ======================================================================
# --- KROK 0: Wczytanie i przygotowanie danych ---
# ======================================================================
sciezka_wejsciowa = r"C:\Users\wlito\OneDrive\Pulpit\Downloads\PMF71_filtered_DO_ANALIZ.csv"

try:
    df = pd.read_csv(sciezka_wejsciowa, sep=";", encoding="utf-8-sig")
except Exception:
    df = pd.read_csv(sciezka_wejsciowa, sep=";", encoding="latin-1")

df.columns = df.columns.astype(str).str.replace('\ufeff', '', regex=False).str.strip()

if 'PMF_ID' not in df.columns or 'Gene' not in df.columns:
    print("Dostępne kolumny w pliku:", df.columns.tolist())
    raise KeyError("Brak kolumny 'PMF_ID' lub 'Gene'. Sprawdź powyższą listę kolumn.")

df['PMF_ID'] = df['PMF_ID'].astype(str).str.strip()
df['Gene'] = df['Gene'].astype(str).str.strip()

# ======================================================================
# --- KROK 1: Definicja grup próbek ---
# ======================================================================
probki_grupa_1 = {'PMF_1', 'PMF_2', 'PMF_4', 'PMF_6', 'PMF_7', 'PMF_8', 'PMF_14', 'PMF_19', 'PMF_21',
                  'PMF_25', 'PMF_31', 'PMF_48', 'PMF_33', 'PMF_35', 'PMF_38', 'PMF_40', 'PMF_42',
                  'PMF_44', 'PMF_45', 'PMF_49', 'PMF_50', 'PMF_52', 'PMF_54', 'PMF_102', 'PMF_72',
                  'PMF_77', 'PMF_79', 'PMF_86', 'PMF_95', 'PMF_98', 'WR_20', 'WR_7'}  # <=60 (32 próbki)

probki_grupa_2 = {'PMF_3', 'PMF_5', 'PMF_9', 'PMF_10', 'PMF_11', 'PMF_12', 'PMF_13', 'PMF_15',
                  'PMF_16', 'PMF_18', 'PMF_20', 'PMF_22', 'PMF_26', 'PMF_28', 'PMF_32', 'PMF_34',
                  'PMF_37', 'PMF_41', 'PMF_43', 'PMF_51', 'PMF_53', 'PMF_55', 'PMF_100', 'PMF_70',
                  'PMF_71', 'PMF_74', 'PMF_84', 'PMF_91', 'PMF_92', 'WR_10', 'WR_12', 'WR_15',
                  'WR_17', 'WR_21', 'WR_22', 'WR_3', 'WR_4', 'WR_6', 'WR_9'}  # >60 (39 próbek)

# ======================================================================
# --- KROK 2: Przypisanie Nazwy Grupy i filtracja próbek ---
# ======================================================================
mapa_grup = {}
for sample in probki_grupa_1:
    mapa_grup[sample] = '<=60'
for sample in probki_grupa_2:
    mapa_grup[sample] = '>60'

df['Nazwa_grupy'] = df['PMF_ID'].map(mapa_grup)
df_wynik = df.dropna(subset=['Nazwa_grupy']).copy()

# ======================================================================
# --- KROK 2.1: Filtracja Białą Listą (Usunięcie szumu / TTN / monogenowych) ---
# ======================================================================
print("\n" + "=" * 50)
print("--- APLIKOWANIE BIAŁEJ LISTY GENÓW ---")
wiersze_przed_whitelist = len(df_wynik)
df_wynik = df_wynik[df_wynik['Gene'].isin(whitelist_genes)].copy()
wiersze_po_whitelist = len(df_wynik)
print(f"Liczba wierszy przed filtrem whitelisty: {wiersze_przed_whitelist}")
print(f"Liczba wierszy po odfiltrowaniu szumu:    {wiersze_po_whitelist}")
print(f"Pozostałe unikalne geny: {df_wynik['Gene'].nunique()}")

# ======================================================================
# --- KROK 2.5: Filtracja 5% częstości występowania + wymuszenie MPL ---
# ======================================================================
print("\n" + "=" * 50)
print("--- APLIKOWANIE FILTRU 5% ---")

total_patients = df_wynik['PMF_ID'].nunique()
threshold_val = 0.05 * total_patients

print(f"Całkowita liczba pacjentów zaklasyfikowanych do grup: {total_patients}")
print(f"Próg 5% oznacza występowanie u minimum: {threshold_val:.2f} pacjentów (czyli min. {round(threshold_val)} pacjentów)")

gene_patient_counts = df_wynik.groupby('Gene')['PMF_ID'].nunique()
frequent_genes = gene_patient_counts[gene_patient_counts >= threshold_val].index.tolist()

if 'MPL' not in frequent_genes and 'MPL' in gene_patient_counts.index:
    print("-> UWAGA: Wymuszam dodanie genu MPL do listy pomimo niespełnienia warunku 5%.")
    frequent_genes.append('MPL')

wiersze_przed_5proc = len(df_wynik)
df_wynik = df_wynik[df_wynik['Gene'].isin(frequent_genes)].copy()
wiersze_po_5proc = len(df_wynik)

print(f"Liczba genów po filtracji 5%: {len(frequent_genes)}")
print(f"Liczba wierszy (mutacji) po filtracji 5%: {wiersze_po_5proc}")
print(f"Wybrane geny: {sorted(df_wynik['Gene'].unique())}")
print("=" * 50 + "\n")

# ======================================================================
# --- KROK 3: Wybór i kolejność kolumn wynikowych ---
# ======================================================================
wybrane_kolumny = [
    'PMF_ID',
    'Gene',
    'Nazwa_grupy',
    'Effect',
    'Pathogenicity_Score',
    'Sample_Variant_Allele_Frequency',
    'Classification',
    'HGVS_Protein',
    'HGVS_Coding',
    'Sample_Coverage_Alternate'
]

df_wynik = df_wynik[wybrane_kolumny]

# ======================================================================
# --- KROK 4: Zapis do pliku CSV ---
# ======================================================================
sciezka_zapisu = r'C:\Users\wlito\OneDrive\Pulpit\Downloads\3AGE60_pie_new.csv'
df_wynik.to_csv(sciezka_zapisu, index=False, sep=',', encoding='utf-8-sig')

print(f"Pomyślnie wyeksportowano {len(df_wynik)} wierszy do pliku:\n{sciezka_zapisu}")

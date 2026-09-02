import pandas as pd

sciezka_wejsciowa = (
    r"C:\Users\wlito\OneDrive\Pulpit\Downloads\PMF71_filtered_DO_ANALIZ.csv"
)

try:
    df = pd.read_csv(sciezka_wejsciowa, sep=",", encoding="latin-1")
except Exception:
    df = pd.read_csv(sciezka_wejsciowa, sep=";", encoding="utf-8-sig")

df.columns = (
    df.columns.astype(str).str.replace("\ufeff", "", regex=False).str.strip()
)
df["PMF_ID"] = df["PMF_ID"].astype(str).str.strip()
df["Gene"] = df["Gene"].astype(str).str.strip()

print(f"Start: {len(df)} wierszy, {df['Gene'].nunique()} unikalnych genów")

##########################################################################
# --- FILTR 1: Pathogenicity Score >= 2.0 ---
df["Pathogenicity_Score"] = pd.to_numeric(
    df["Pathogenicity_Score"], errors="coerce"
)
df = df[df["Pathogenicity_Score"] >= 2.0]
print(f"Po Pathogenicity >= 2.0: {len(df)} wierszy")

# --- FILTR 2:  Sample_Coverage_Alternate >= 4.0 ---
df["Sample_Coverage_Alternate"] = pd.to_numeric(
    df["Sample_Coverage_Alternate"], errors="coerce"
)
df = df[df["Sample_Coverage_Alternate"] >= 4.0]
print(f"Po Coverage Alternate >= 4.0: {len(df)} wierszy")

# --- FILTR 3: Bezwzględne wycięcie wariantów intronowych ---
# Odrzucamy każdy wariant, który dotyczy intronu
df = df[~df["Effect"].astype(str).str.contains("intron_variant", na=False)]
print(f"Po usunięciu wariantów intronowych: {len(df)} wierszy")

# --- Sample_Variant_Allele_Frequency >= 0.05 ---
if "Sample_Variant_Allele_Frequency" in df.columns:
    df["Sample_Variant_Allele_Frequency"] = pd.to_numeric(
        df["Sample_Variant_Allele_Frequency"], errors="coerce"
    )
    df = df[df["Sample_Variant_Allele_Frequency"] >= 0.05]
    print(f"Po filtrze VAF >= 0.05: {len(df)} wierszy")

##########################################################################

# --- KROK: Ograniczenie do badanych 71 pacjentów w grupach ---
probki_pon60 = {'PMF_1', 'PMF_2', 'PMF_4', 'PMF_6', 'PMF_7', 'PMF_8', 'PMF_14', 'PMF_19', 'PMF_21',
                  'PMF_25', 'PMF_31', 'PMF_48', 'PMF_33', 'PMF_35', 'PMF_38', 'PMF_40', 'PMF_42',
                  'PMF_44', 'PMF_45', 'PMF_49', 'PMF_50', 'PMF_52', 'PMF_54', 'PMF_102', 'PMF_72',
                  'PMF_77', 'PMF_79', 'PMF_86', 'PMF_95', 'PMF_98', 'WR_20', 'WR_7'}

probki_pow60 = {'PMF_3', 'PMF_5', 'PMF_9', 'PMF_10', 'PMF_11', 'PMF_12', 'PMF_13', 'PMF_15',
                  'PMF_16', 'PMF_18', 'PMF_20', 'PMF_22', 'PMF_26', 'PMF_28', 'PMF_32', 'PMF_34',
                  'PMF_37', 'PMF_41', 'PMF_43', 'PMF_51', 'PMF_53', 'PMF_55', 'PMF_100', 'PMF_70',
                  'PMF_71', 'PMF_74', 'PMF_84', 'PMF_91', 'PMF_92', 'WR_10', 'WR_12', 'WR_15',
                  'WR_17', 'WR_21', 'WR_22', 'WR_3', 'WR_4', 'WR_6', 'WR_9'}

mapa = {s: "ponizej60" for s in probki_pon60}
mapa.update({s: "powyzej60" for s in probki_pow60})

df["Nazwa_grupy"] = df["PMF_ID"].map(mapa)
df = df.dropna(subset=["Nazwa_grupy"]).copy()

##########################################################################
# --- FILTR 4: Częstość genu >= 5% pacjentów ---
total_pts = df["PMF_ID"].nunique()
prog_pacjentow = 0.05 * total_pts
pacjenci_per_gen = df.groupby("Gene")["PMF_ID"].nunique()
##########################################################################

geny_5_proc = pacjenci_per_gen[pacjenci_per_gen >= prog_pacjentow].index.tolist()
if "MPL" in pacjenci_per_gen.index and "MPL" not in geny_5_proc:
    geny_5_proc.append("MPL")

df_final = df[df["Gene"].isin(geny_5_proc)].copy()

print(f"\n--- PODSUMOWANIE KOŃCOWE ---")
print(f"Liczba pacjentów w kohorcie: {total_pts}")
print(
    f"Minimalna liczba pacjentów z mutacją w genie: {prog_pacjentow:.2f} (próg 5%)"
)
print(f"Liczba genów po filtrze: {df_final['Gene'].nunique()}")
print(f"Liczba rekordów (mutacji): {len(df_final)}")
print("\nLista genów:", sorted(df_final["Gene"].unique()))

# Zapis do pliku
sciezka_wyjsciowa = (
    r"C:\Users\wlito\OneDrive\Pulpit\Downloads\2AGE60_pie_new.csv"
)
df_final.to_csv(sciezka_wyjsciowa, index=False, sep=",", encoding="utf-8-sig")

#--- PODSUMOWANIE KOŃCOWE ---
#Liczba pacjentów w kohorcie: 71
#Minimalna liczba pacjentów z mutacją w genie: 3.55 (próg 5%)
#Liczba genów po filtrze: 66
#Liczba rekordów (mutacji): 485

#Lista genów: ['ABCA4', 'ACADS', 'ADGRV1', 'APC2', 'APOB', 'ASXL1',
# 'ATG7', 'ATM', 'ATP7B', 'BRCA2', 'BTD', 'CALR', 'CDH23', 'CEP290',
# 'CFHR5', 'CFTR', 'CHEK2', 'COL9A2', 'COQ2', 'CUX1', 'DNAH2', 'DNAH9',
# 'EZH2', 'FBN2', 'FMN2', 'FN1', 'FSIP2', 'GJB2', 'HTT', 'IFIH1', 'IRF2BPL',
# 'JAK2', 'KRT83', 'LAMB3', 'MPL', 'MYCN', 'NEB', 'PAH', 'PCDH15', 'PISD',
# 'PLEKHG2', 'PNPLA1', 'REN', 'ROR2', 'RPGR', 'RYR1', 'RYR3', 'SLC45A1',
# 'SLCO1B3', 'SNORD118', 'SPG7', 'SPTB', 'STAG2', 'SYNJ1', 'TECTA', 'TENM3',
# 'TET2', 'TPR', 'TSHZ1', 'TTN', 'VPS13B', 'VWA3B', 'VWF', 'WNK1', 'ZMYM3',
# 'ZNF462']

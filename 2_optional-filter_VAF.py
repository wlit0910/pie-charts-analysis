import pandas as pd


def filter_mutations(file_path):
    try:
        df = pd.read_csv(file_path, sep=";", encoding="utf-8-sig")
    except Exception:
        df = pd.read_csv(file_path, sep=";", encoding="latin-1")

    # 2. Precyzyjne oczyszczenie nazw kolumn z ukrytych znaków i spacji
    df.columns = df.columns.astype(str).str.replace('\ufeff', '', regex=False).str.strip()
    initial_count = len(df)

    df.columns = df.columns.str.strip()

    # --- KROK 1: Filtracja VAF (>= 5% 0.05) ---
    df['Sample_Variant_Allele_Frequency'] = pd.to_numeric(df['Sample_Variant_Allele_Frequency'], errors='coerce')
    df = df[df['Sample_Variant_Allele_Frequency'] >= 0.05]

    final_count = len(df)
    deleted_rows = initial_count - final_count

    print(f"--- ANALIZA DLA PLIKU: {file_path} ---")
    print(f"Liczba wierszy przed filtracją: {initial_count}")
    print(f"Liczba wierszy po filtracji:    {final_count}")
    print(f"Usunięto łącznie:               {deleted_rows} wierszy\n")

    return df


file_path = r"C:\Users\wlito\OneDrive\Pulpit\Downloads\PMF71_filtered.csv"
output_path = r"C:\Users\wlito\OneDrive\Pulpit\Downloads\PMF71_vaf_filtered.csv"

df_filtered = filter_mutations(file_path)
df_filtered.to_csv(output_path, index=False, sep=';', encoding='utf-8-sig')

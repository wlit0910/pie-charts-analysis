import pandas as pd


def filter_by_genes(file_path, target_genes):
    try:
        df = pd.read_csv(file_path, sep=";", encoding="utf-8-sig")
    except Exception:
        df = pd.read_csv(file_path, sep=";", encoding="latin-1")

    # 2. Oczyszczenie nazw kolumn z BOM i spacji
    df.columns = df.columns.astype(str).str.replace('\ufeff', '', regex=False).str.strip()
    initial_count = len(df)

    df['Gene'] = df['Gene'].astype(str).str.strip()

    # --- KROK: Filtracja tylko dla wybranych genów (wszystkie kolumny zostają) ---
    df_filtered = df[df['Gene'].isin(target_genes)].copy()

    final_count = len(df_filtered)
    deleted_rows = initial_count - final_count

    print(f"--- ANALIZA DLA PLIKU: {file_path} ---")
    print(f"Liczba wierszy przed filtracją: {initial_count}")
    print(f"Liczba wierszy po filtracji:    {final_count}")
    print(f"Usunięto łącznie:               {deleted_rows} wierszy\n")
    print("Podsumowanie liczby wariantów w wybranych genach:")
    print(df_filtered['Gene'].value_counts())

    return df_filtered


wybrane_geny = ["ASXL1", "EZH2", "ZMYM3"]

file_path = r"C:\Users\wlito\OneDrive\Pulpit\Downloads\PMF71_filtered.csv"
output_path = r"C:\Users\wlito\OneDrive\Pulpit\Downloads\PMF71_ASXL1_EZH2_ZMYM3.csv"

df_result = filter_by_genes(file_path, wybrane_geny)
df_result.to_csv(output_path, index=False, sep=';', encoding='utf-8-sig')
print(f"\nZapisano przefiltrowany plik do: {output_path}")

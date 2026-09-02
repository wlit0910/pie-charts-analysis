import pandas as pd


def filter_mutations(file_path):
    df = pd.read_csv(file_path, sep=",", encoding='latin-1')
    initial_count = len(df)
  
    df.columns = df.columns.str.strip()

    ###########################################################################################3
    # --- KROK 1: Filtracja Pathogenicity_Score (>= 2.0) ---
    df['Pathogenicity_Score'] = pd.to_numeric(df['Pathogenicity_Score'], errors='coerce')
    df = df[df['Pathogenicity_Score'] >= 2.0]

    # --- KROK 2: Filtracja jakości pokrycia (Sample_Coverage_Alternate >= 4.0) ---
    df['Sample_Coverage_Alternate'] = pd.to_numeric(df['Sample_Coverage_Alternate'], errors='coerce')
    df = df[df['Sample_Coverage_Alternate'] >= 4.0]

    # --- KROK 3: Usuwanie wariantów intronowych z kolumny Effect ---
    def clean_effect(val):
        if not isinstance(val, str):
            return None
        # Rozbijamy po "|" i usuwamy spacje
        effects = [eff.strip() for eff in val.split('|')]
        # Odrzucamy wszystkie elementy równe 'intron_variant'
        valid_effects = [eff for eff in effects if eff != 'intron_variant']
        # Jeśli coś zostało, łączymy z powrotem znakiem "|"
        if valid_effects:
            return '|'.join(valid_effects)
        return None  # Zwraca None, jeśli wiersz miał tylko intron_variant

    df['Effect'] = df['Effect'].apply(clean_effect)

    ###########################################################################################3

    # Odrzucamy wiersze, które po oczyszczeniu z intronów zostały puste
    df = df.dropna(subset=['Effect'])

    final_count = len(df)
    deleted_rows = initial_count - final_count

    print(f"--- ANALIZA DLA PLIKU: {file_path} ---")
    print(f"Liczba wierszy przed filtracją: {initial_count}")
    print(f"Liczba wierszy po filtracji:    {final_count}")
    print(f"Usunięto łącznie:               {deleted_rows} wierszy\n")

    return df


file_path = r"C:\Users\wlito\OneDrive\Pulpit\Downloads\PMF_71_zestawienie_evai.csv"
output_path = r"C:\Users\wlito\OneDrive\Pulpit\Downloads\PMF71_FILTERED.csv"

df_filtered = filter_mutations(file_path)
df_filtered.to_csv(output_path, index=False, sep=';', encoding='utf-8-sig')

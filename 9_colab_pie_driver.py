import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# ======================================================================
# --- KROK 1: Wczytanie danych i definicja grup ---
# ======================================================================
df = pd.read_csv(
    r"/content/drive/MyDrive/Colab Notebooks/dane_pie/KL_09.2026/3DRIVER_pie_new.csv", sep=","
)

grupy = {
    "JAK2": {
        "PMF_20","PMF_25","PMF_33","PMF_34","PMF_38","PMF_45",
                  "PMF_49","PMF_102","PMF_77","PMF_6","PMF_41","PMF_53",
                  "PMF_86","PMF_95","WR_10","WR_15","WR_22","WR_7","PMF_2",
                  "PMF_5","PMF_7","PMF_11","PMF_12","PMF_16","PMF_18","PMF_28",
                  "PMF_37","PMF_71","PMF_74","PMF_79","PMF_98","WR_21","WR_3","WR_9"
    },

    "MPL": {'PMF_9', 'PMF_100', 'PMF_92', 'WR_6'},

    "CALR": {
        "PMF_31","PMF_35","PMF_52","WR_12","PMF_3","PMF_4","PMF_8",
                  "PMF_40","PMF_44","PMF_54","PMF_14","PMF_15","PMF_43","PMF_91","WR_17"
    },

    "Triple Negative": {
        "PMF_1","PMF_10","PMF_13","PMF_19","PMF_21","PMF_22","PMF_48",
                  "WR_20","PMF_32","PMF_42","PMF_50","PMF_26","PMF_51","PMF_55",
                  "PMF_70","PMF_72","PMF_84","WR_4"
    } 
}

# ======================================================================
# --- KROK 2: Definicja kategorii funkcjonalnych i kolorów ---
# ======================================================================
kategorie_genow = {
    # === Kategorie z publikacji ===
    'ASXL1': 'Chromatin modification',
    'EZH2': 'Chromatin modification',
    'ZMYM3': 'Chromatin modification',

    'TET2': 'DNA methylation',
    'JAK2': 'Signaling',
    'MPL': 'Signaling',
    'CALR': 'Signaling',

    # === Pozostałe geny ===
    'C3': 'Immune Response',
    'CFHR5': 'Immune Response',
    'ACADS': 'Metabolism & Enzymes',
    'BTD': 'Metabolism & Enzymes',
    'COQ2': 'Metabolism & Enzymes',
    'REN': 'Metabolism & Enzymes',
    'AARS2': 'RNA Processing & Translation',
    'SNORD118': 'RNA Processing & Translation',
    'PLEKHG2': 'Signaling',
    'RYR3': 'Calcium Channel; Signaling',
    'COL9A2': 'Structural',
    'FMN2': 'Cytoskeleton Organization',
    'LAMB3': 'Cell Adhesion & ECM',
    'RPGR': 'Signaling',
    'SLC45A1': 'Transport',
    'SLCO1B3': 'Transport',

    'CDHR1': 'Adhesion; Calcium Ion Binding',
    'HMCN1': 'Adhesion; ECM; Calcium Ion Binding',
    'KIRREL2': 'Cell Adhesion & ECM',
    'IRF2BPL': 'Transcription Factor',
    'IFIH1': 'Immune Response',
    'RYR1': 'Calcium Channel; Signaling',
    'ABO': 'Metabolism & Enzymes',
    'VPS13B': 'Protein Trafficking',
    'KRT83': 'Structural / Cytoskeleton',
    'VWA3B': 'Transcription / DNA Repair / Transport',

    # nowe geny 
    'STAG2': 'Transcription Factor',
    'CUX1': 'Transcription Factor',
    'ATM': 'Transcription / DNA Repair / Transport',
    'CHEK2': 'Transcription / DNA Repair / Transport',
    'BRCA2': 'Transcription / DNA Repair / Transport',
    'MYCN': 'Transcription Factor',
    'APC2': 'Signaling',
    'VWF': 'Signaling'
}

kolory_kategorii = {
    # Kategorie z publikacji
    'Chromatin modification': '#1f77b4',        # chłodny, stabilny niebieski
    'DNA methylation': '#49eb34',               # zielony, kontrastowy
    'Signaling': '#ff7f0e',                     # intensywny pomarańczowy

    'Structural / Cytoskeleton': '#85145b',     #
    # Kategorie pozostałe
    'Immune Response': '#d62728',               # czerwony, mocny
    'Metabolism & Enzymes': '#9467bd',          # fioletowy
    'RNA Processing & Translation': '#8c564b',  # ciepły brąz
    'Calcium Channel; Signaling': '#e377c2',    # różowy, ale stonowany
    'Structural': '#17becf',                    # turkus
    'Cytoskeleton Organization': '#7f7f7f',     # neutralny szary
    'Cell Adhesion & ECM': '#2ca02c',           # zielony (spójny z ECM)
    'Adhesion; Calcium Ion Binding': '#98df8a', # jasna zieleń
    'Adhesion; ECM; Calcium Ion Binding': '#aec7e8', # jasny niebieski
    'Protein Trafficking': '#bcbd22',           # oliwkowy
    'Transport': '#0b19b8',                     # niebieski (transport = stabilność)
    'Transcription Factor': '#d4715b',          # jasny koralowy
    'Transcription / DNA Repair / Transport': '#d42080', # pastelowy fiolet
    'Other / Unclassified': '#000000'           # czarny
}

print("Rozpoczynam generowanie wykresów...\n")

# ======================================================================
# --- KROK 3: Generowanie wykresów ---
# ======================================================================

# ======================================================================
# --- KROK 3: Generowanie wykresów ---
# ======================================================================

for nazwa_grupy, probki_w_grupie in grupy.items():

    df_grupa = df[df["PMF_ID"].isin(probki_w_grupie)]
    liczba_pacjentow = len(probki_w_grupie)

    gene_counts = df_grupa.groupby("Gene")["PMF_ID"].nunique()

    TRYB_OBLICZEN = "PACJENCI"

    if TRYB_OBLICZEN == "PACJENCI":
        procenty = (gene_counts / liczba_pacjentow) * 100
        wybrane_geny = procenty[procenty >= 5.0]
    else:
        suma_wszystkich_mutacji = gene_counts.sum()
        procenty = (gene_counts / suma_wszystkich_mutacji) * 100
        wybrane_geny = procenty

    if wybrane_geny.empty:
        print(f"Pominięto grupę {nazwa_grupy} - brak genów spełniających kryteria.")
        continue

    # ==================================================================
    # --- Sortowanie i grupowanie według kategorii funkcjonalnych ---
    # ==================================================================
    temp_df = pd.DataFrame({"Procent": wybrane_geny})
    temp_df["Kategoria"] = temp_df.index.map(
        lambda x: kategorie_genow.get(x, "Other / Unclassified")
    )
    temp_df = temp_df.sort_values(by=["Kategoria", "Procent"], ascending=[True, False])

    wybrane_geny = temp_df["Procent"]
    kolory_dla_genow = [kolory_kategorii[kat] for kat in temp_df["Kategoria"]]

    # Wypisanie genów widocznych na wykresie dla bieżącej grupy
    lista_genow_wykres = wybrane_geny.index.tolist()
    print(f"\n--- Geny na wykresie dla grupy '{nazwa_grupy}' (n={len(lista_genow_wykres)}) ---")
    print(lista_genow_wykres)

    # ======================================================================
    # >>> USTAWIENIA WYGLĄDU <<<
    # ======================================================================
    ODLEGLOSC_TEKSTU_W_POZIONIE = 1.35
    ODLEGLOSC_TEKSTU_W_PIONIE = 1.25
    MIN_ODSTEP_Y = 0.10
    ODSUNIECIE_TYTULU = 90
    ROZMIAR_WYKRESU = (16, 10)

    TYTUL = f"Driver group: {nazwa_grupy}\n(n = {liczba_pacjentow})"

    ROZMIAR_CZCIONKI_TYTULU = 15
    ROZMIAR_CZCIONKI_ETYKIET = 14
    GRUBOŚĆ_LINII = 1.0

    fig, ax = plt.subplots(figsize=ROZMIAR_WYKRESU)

    # Rysowanie koła
    wedges, texts = ax.pie(
        wybrane_geny.values,
        startangle=140,
        colors=kolory_dla_genow,
        wedgeprops={"edgecolor": "white", "linewidth": 1.5},
    )

    bbox_props = dict(boxstyle="square,pad=0.3", fc="w", ec="k", lw=0, alpha=0)

    # --- ZBIERANIE DANYCH O ETYKIETACH ---
    wszystkie_etykiety = []
    for i, p in enumerate(wedges):
        ang = (p.theta2 - p.theta1) / 2.0 + p.theta1

        if abs(ang % 180) < 0.1:
            ang += 0.1

        y_slice = np.sin(np.deg2rad(ang))
        x_slice = np.cos(np.deg2rad(ang))
        connectionstyle = f"angle,angleA=0,angleB={ang}"

        nazwa_genu = wybrane_geny.index[i]
        procent_wartosc = wybrane_geny.iloc[i]
        tekst_etykiety = f"{nazwa_genu} ({procent_wartosc:.1f}%)"
        kolor_genu = kolory_dla_genow[i]

        wszystkie_etykiety.append(
            {
                "y_slice": y_slice,
                "x_slice": x_slice,
                "tekst": tekst_etykiety,
                "kolor": kolor_genu,
                "conn_style": connectionstyle,
            }
        )

    # Podział i sortowanie
    etykiety_prawe = [e for e in wszystkie_etykiety if e["x_slice"] >= 0]
    etykiety_lewe = [e for e in wszystkie_etykiety if e["x_slice"] < 0]

    etykiety_prawe.sort(key=lambda x: x["y_slice"])
    etykiety_lewe.sort(key=lambda x: x["y_slice"], reverse=True)

    # Funkcja rysująca
    def rysuj_posortowane_etykiety(lista_etykiet, strona_x):
        poprzedni_y = None
        for dane in lista_etykiet:
            y_text = ODLEGLOSC_TEKSTU_W_PIONIE * dane["y_slice"]

            if poprzedni_y is not None:
                if strona_x > 0:
                    if y_text < poprzedni_y + MIN_ODSTEP_Y:
                        y_text = poprzedni_y + MIN_ODSTEP_Y
                else:
                    if y_text > poprzedni_y - MIN_ODSTEP_Y:
                        y_text = poprzedni_y - MIN_ODSTEP_Y

            # Zabezpieczenie przed MemoryError przy tight bbox
            y_text = max(-2.2, min(2.2, y_text))
            poprzedni_y = y_text

            kw = dict(
                arrowprops=dict(
                    arrowstyle="-",
                    color="black",
                    lw=GRUBOŚĆ_LINII,
                    connectionstyle=dane["conn_style"],
                ),
                bbox=bbox_props,
                zorder=0,
                va="center",
            )
            horizontalalignment = "left" if strona_x > 0 else "right"

            ax.annotate(
                dane["tekst"],
                xy=(dane["x_slice"], dane["y_slice"]),
                xytext=(ODLEGLOSC_TEKSTU_W_POZIONIE * strona_x, y_text),
                horizontalalignment=horizontalalignment,
                **kw,
                fontsize=ROZMIAR_CZCIONKI_ETYKIET,
                fontweight="bold",
                color=dane["kolor"],
            )

    rysuj_posortowane_etykiety(etykiety_prawe, strona_x=1)
    rysuj_posortowane_etykiety(etykiety_lewe, strona_x=-1)

    ax.set_title(
        TYTUL,
        fontsize=ROZMIAR_CZCIONKI_TYTULU,
        fontweight="bold",
        pad=ODSUNIECIE_TYTULU,
    )

    legend_kat = [
        mpatches.Patch(color=kolor, label=kat)
        for kat, kolor in kolory_kategorii.items()
    ]
    ax.legend(
        handles=legend_kat,
        title="Functional categories",
        loc="upper left",
        bbox_to_anchor=(1.3, 1.0),
        frameon=False,
        fontsize=14,
        title_fontproperties={"weight": "bold", "size": 14},
    )

    nazwa_pliku = f"Wykres_{nazwa_grupy}_{TRYB_OBLICZEN}.png"
    #plt.savefig(nazwa_pliku, dpi=200, bbox_inches="tight")
    print(f"-> Zapisano: {nazwa_pliku}")

    plt.show()
    plt.close(fig)

print("\nKoniec pracy!")

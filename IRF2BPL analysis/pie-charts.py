import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# ======================================================================
# --- KROK 1: Wczytanie danych i definicja grup pacjentów ---
# ======================================================================
df = pd.read_csv(
    r"/content/drive/MyDrive/Colab Notebooks/dane_pie/KL_09.2026/3DRIVER_pie_new.csv",
    sep=",",
)

df["Gene"] = df["Gene"].astype(str).str.strip()
df["PMF_ID"] = df["PMF_ID"].astype(str).str.strip()

grupy = {
    "JAK2": {
        "PMF_20", "PMF_25", "PMF_33", "PMF_34", "PMF_38", "PMF_45",
        "PMF_49", "PMF_102", "PMF_77", "PMF_6", "PMF_41", "PMF_53",
        "PMF_86", "PMF_95", "WR_10", "WR_15", "WR_22", "WR_7", "PMF_2",
        "PMF_5", "PMF_7", "PMF_11", "PMF_12", "PMF_16", "PMF_18", "PMF_28",
        "PMF_37", "PMF_71", "PMF_74", "PMF_79", "PMF_98", "WR_21", "WR_3", "WR_9",
    },
    "MPL": {"PMF_9", "PMF_100", "PMF_92", "WR_6"},
    "CALR": {
        "PMF_31", "PMF_35", "PMF_52", "WR_12", "PMF_3", "PMF_4", "PMF_8",
        "PMF_40", "PMF_44", "PMF_54", "PMF_14", "PMF_15", "PMF_43", "PMF_91", "WR_17",
    },
    "Triple Negative": {
        "PMF_1", "PMF_10", "PMF_13", "PMF_19", "PMF_21", "PMF_22", "PMF_48",
        "WR_20", "PMF_32", "PMF_42", "PMF_50", "PMF_26", "PMF_51", "PMF_55",
        "PMF_70", "PMF_72", "PMF_84", "WR_4",
    },
}

# Identyfikacja chorych z mutacją w IRF2BPL
pacjenci_irf2bpl = set(df[df["Gene"] == "IRF2BPL"]["PMF_ID"].unique())
print(f"Liczba pacjentów z mutacją w IRF2BPL w całym zbiorze: {len(pacjenci_irf2bpl)}")

# ======================================================================
# --- KROK 2: Słownik kategorii funkcjonalnych i paleta kolorów ---
# ======================================================================
kategorie_genow = {
    # Chromatin & Epigenetics
    "ASXL1": "Chromatin modification",
    "EZH2": "Chromatin modification",
    "ZMYM3": "Chromatin modification",
    "TET2": "DNA methylation",
    # Signaling
    "JAK2": "Signaling",
    "MPL": "Signaling",
    "CALR": "Signaling",
    "PLEKHG2": "Signaling",
    "RPGR": "Signaling",
    "APC2": "Signaling",
    "VWF": "Signaling",
    "RYR3": "Calcium Channel; Signaling",
    "RYR1": "Calcium Channel; Signaling",
    # Immune Response
    "C3": "Immune Response",
    "CFHR5": "Immune Response",
    "IFIH1": "Immune Response",
    # Metabolism & Enzymes
    "ACADS": "Metabolism & Enzymes",
    "BTD": "Metabolism & Enzymes",
    "COQ2": "Metabolism & Enzymes",
    "REN": "Metabolism & Enzymes",
    "ABO": "Metabolism & Enzymes",
    # RNA Processing & Translation
    "AARS2": "RNA Processing & Translation",
    "SNORD118": "RNA Processing & Translation",
    # Structural, Cytoskeleton & Adhesion
    "COL9A2": "Structural",
    "FMN2": "Cytoskeleton Organization",
    "LAMB3": "Cell Adhesion & ECM",
    "KIRREL2": "Cell Adhesion & ECM",
    "CDHR1": "Adhesion; Calcium Ion Binding",
    "HMCN1": "Adhesion; ECM; Calcium Ion Binding",
    "KRT83": "Structural / Cytoskeleton",
    # Transport & Trafficking
    "SLC45A1": "Transport",
    "SLCO1B3": "Transport",
    "VPS13B": "Protein Trafficking",
    # Połączona grupa: Transcription & DNA Repair / Transport
    "IRF2BPL": "Transcription & DNA Repair / Transport",
    "STAG2": "Transcription & DNA Repair / Transport",
    "CUX1": "Transcription & DNA Repair / Transport",
    "MYCN": "Transcription & DNA Repair / Transport",
    "VWA3B": "Transcription & DNA Repair / Transport",
    "ATM": "Transcription & DNA Repair / Transport",
    "CHEK2": "Transcription & DNA Repair / Transport",
    "BRCA2": "Transcription & DNA Repair / Transport",
    "TP53": "Transcription & DNA Repair / Transport",
}

kolory_kategorii = {
    "Chromatin modification": "#1f77b4",
    "DNA methylation": "#49eb34",
    "Signaling": "#ff7f0e",
    "Structural / Cytoskeleton": "#85145b",
    "Immune Response": "#d62728",
    "Metabolism & Enzymes": "#9467bd",
    "RNA Processing & Translation": "#8c564b",
    "Calcium Channel; Signaling": "#e377c2",
    "Structural": "#17becf",
    "Cytoskeleton Organization": "#7f7f7f",
    "Cell Adhesion & ECM": "#2ca02c",
    "Adhesion; Calcium Ion Binding": "#98df8a",
    "Adhesion; ECM; Calcium Ion Binding": "#aec7e8",
    "Protein Trafficking": "#bcbd22",
    "Transport": "#0b19b8",
    "Transcription & DNA Repair / Transport": "#d42080",
    "Other / Unclassified": "#000000",
}

# ======================================================================
# --- KROK 3: Generowanie wykresów z wykluczeniem IRF2BPL i driverów ---
# ======================================================================
# Wykluczamy drivery oraz sam gen IRF2BPL z etykiet i plastrów wykresu
geny_do_wykluczenia = ["JAK2", "MPL", "CALR", "IRF2BPL"]

print("\nRozpoczynam generowanie wykresów...")

for nazwa_grupy, probki_w_grupie in grupy.items():

    # Grupa badawcza: pacjenci z danego podtypu niosący mutację w IRF2BPL
    pacjenci_grupy_irf2bpl = probki_w_grupie.intersection(pacjenci_irf2bpl)
    n_pacjentow_podgrupy = len(pacjenci_grupy_irf2bpl)

    if n_pacjentow_podgrupy == 0:
        print(f"\nPominięto grupę '{nazwa_grupy}': brak pacjentów z mutacją w IRF2BPL.")
        continue

    # Filtrowanie rekordów dla wyselekcjonowanych pacjentów z wykluczeniem genów
    df_grupa = df[df["PMF_ID"].isin(pacjenci_grupy_irf2bpl)]
    df_grupa = df_grupa[~df_grupa["Gene"].isin(geny_do_wykluczenia)]

    # Zliczanie unikalnych pacjentów per gen współwystępujący
    gene_counts = df_grupa.groupby("Gene")["PMF_ID"].nunique()

    # Udział pacjentów z daną ko-mutacją względem grupy IRF2BPL+ w danym podtypie
    procenty = (gene_counts / n_pacjentow_podgrupy) * 100
    wybrane_geny = procenty[procenty > 0]

    if wybrane_geny.empty:
        print(f"\nPominięto grupę '{nazwa_grupy}': brak dodatkowych mutacji poza IRF2BPL i driverami.")
        continue

    # Porządkowanie według kategorii i częstości
    temp_df = pd.DataFrame({"Procent": wybrane_geny})
    temp_df["Kategoria"] = temp_df.index.map(
        lambda x: kategorie_genow.get(x, "Other / Unclassified")
    )
    temp_df = temp_df.sort_values(by=["Kategoria", "Procent"], ascending=[True, False])

    wybrane_geny = temp_df["Procent"]
    kolory_dla_genow = [kolory_kategorii.get(kat, "#000000") for kat in temp_df["Kategoria"]]

    print(f"\n--- Współwystępujące geny u pacjentów IRF2BPL+ w grupie '{nazwa_grupy}' (n={n_pacjentow_podgrupy}) ---")
    for g, p in wybrane_geny.items():
        print(f"  * {g}: {p:.1f}% ({int(round(p * n_pacjentow_podgrupy / 100))}/{n_pacjentow_podgrupy} pacjentów)")

    # Parametry graficzne
    ROZMIAR_WYKRESU = (16, 10)
    TYTUL = f"Co-occurring mutations with IRF2BPL (excl. JAK2, CALR, MPL & IRF2BPL)\nGroup: {nazwa_grupy} (IRF2BPL+ n = {n_pacjentow_podgrupy})"

    fig, ax = plt.subplots(figsize=ROZMIAR_WYKRESU)

    wedges, texts = ax.pie(
        wybrane_geny.values,
        startangle=140,
        colors=kolory_dla_genow,
        wedgeprops={"edgecolor": "white", "linewidth": 1.5},
    )

    bbox_props = dict(boxstyle="square,pad=0.3", fc="w", ec="k", lw=0, alpha=0)

    wszystkie_etykiety = []
    for i, p in enumerate(wedges):
        ang = (p.theta2 - p.theta1) / 2.0 + p.theta1
        if abs(ang % 180) < 0.1:
            ang += 0.1

        y_slice = np.sin(np.deg2rad(ang))
        x_slice = np.cos(np.deg2rad(ang))

        nazwa_genu = wybrane_geny.index[i]
        procent_wartosc = wybrane_geny.iloc[i]

        wszystkie_etykiety.append(
            {
                "y_slice": y_slice,
                "x_slice": x_slice,
                "tekst": f"{nazwa_genu} ({procent_wartosc:.1f}%)",
                "kolor": kolory_dla_genow[i],
                "conn_style": f"angle,angleA=0,angleB={ang}",
            }
        )

    etykiety_prawe = sorted([e for e in wszystkie_etykiety if e["x_slice"] >= 0], key=lambda x: x["y_slice"])
    etykiety_lewe = sorted([e for e in wszystkie_etykiety if e["x_slice"] < 0], key=lambda x: x["y_slice"], reverse=True)

    def rysuj_posortowane_etykiety(lista_etykiet, strona_x):
        poprzedni_y = None
        for dane in lista_etykiet:
            y_text = 1.25 * dane["y_slice"]
            if poprzedni_y is not None:
                if strona_x > 0 and y_text < poprzedni_y + 0.10:
                    y_text = poprzedni_y + 0.10
                elif strona_x < 0 and y_text > poprzedni_y - 0.10:
                    y_text = poprzedni_y - 0.10

            y_text = max(-2.2, min(2.2, y_text))
            poprzedni_y = y_text

            ax.annotate(
                dane["tekst"],
                xy=(dane["x_slice"], dane["y_slice"]),
                xytext=(1.35 * strona_x, y_text),
                horizontalalignment="left" if strona_x > 0 else "right",
                arrowprops=dict(
                    arrowstyle="-",
                    color="black",
                    lw=1.0,
                    connectionstyle=dane["conn_style"],
                ),
                bbox=bbox_props,
                va="center",
                fontsize=13,
                fontweight="bold",
                color=dane["kolor"],
            )

    rysuj_posortowane_etykiety(etykiety_prawe, strona_x=1)
    rysuj_posortowane_etykiety(etykiety_lewe, strona_x=-1)

    ax.set_title(TYTUL, fontsize=15, fontweight="bold", pad=80)

    # Legenda dla kategorii obecnych na wykresie
    kat_obecne = temp_df["Kategoria"].unique()
    legend_kat = [
        mpatches.Patch(color=kolory_kategorii[kat], label=kat)
        for kat in kat_obecne
        if kat in kolory_kategorii
    ]
    ax.legend(
        handles=legend_kat,
        title="Functional categories",
        loc="upper left",
        bbox_to_anchor=(1.3, 1.0),
        frameon=False,
        fontsize=13,
        title_fontproperties={"weight": "bold", "size": 13},
    )

    plt.show()
    plt.close(fig)

print("\nZakończono generowanie wykresów.")
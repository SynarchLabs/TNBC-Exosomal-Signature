import requests
import pandas as pd
import networkx as nx
import matplotlib.pyplot as plt
import io
from pathlib import Path

# Configuración
BASE_DIR = Path("/Users/jose/Desktop/tesis/network_analysis")
OUT_FILE = BASE_DIR / "Panel_AB_Aesthetic_Network.png"
PANEL_GENES = ["HEXA", "H2AZ2", "B2M", "RPL7", "CFL2", "C8A", "RPS10", "HIST1H1B", "CD9"]

STRING_API_URL = "https://version-12-0.string-db.org/api"
SPECIES_HUMAN = 9606

def fetch_network_edges():
    print("Obteniendo datos crudos de interacciones desde STRING...")
    url = f"{STRING_API_URL}/tsv/network"
    params = {
        "identifiers": "%0d".join(PANEL_GENES),
        "species": SPECIES_HUMAN,
        "add_white_nodes": 10,
        "network_flavor": "confidence",
        "caller_identity": "jose_tesis_aci"
    }
    response = requests.post(url, data=params)
    if response.status_code == 200:
        return pd.read_csv(io.StringIO(response.text), sep='\t')
    else:
        print("Error en API:", response.status_code)
        return None

def draw_beautiful_network(df_edges):
    print("Dibujando red premium...")
    G = nx.Graph()
    
    # Añadir aristas (edges) y nodos
    for _, row in df_edges.iterrows():
        node1, node2 = row['preferredName_A'], row['preferredName_B']
        score = row['score']
        G.add_edge(node1, node2, weight=score)

    # Configurar la gráfica
    plt.figure(figsize=(12, 9), facecolor='#FAFAFA')
    ax = plt.gca()
    ax.set_facecolor('#FAFAFA')

    # Posicionamiento: Spring layout (Fruchterman-Reingold)
    pos = nx.spring_layout(G, k=0.5, iterations=50, seed=42)

    # Separar nodos del Panel vs Interactores (Fondo)
    panel_nodes = [n for n in G.nodes() if n in PANEL_GENES]
    other_nodes = [n for n in G.nodes() if n not in PANEL_GENES]

    # Dibujar Aristas (líneas)
    edges = G.edges()
    weights = [G[u][v]['weight'] for u, v in edges]
    nx.draw_networkx_edges(G, pos, edgelist=edges, alpha=0.4, width=[w * 2 for w in weights], edge_color="#A0AAB5")

    # Dibujar Nodos del Panel (Grandes, color premium)
    nx.draw_networkx_nodes(G, pos, nodelist=panel_nodes, node_size=2500, node_color="#E07B7B", 
                           edgecolors="white", linewidths=3, alpha=0.95)
    
    # Dibujar Nodos Secundarios (Pequeños, color sutil)
    nx.draw_networkx_nodes(G, pos, nodelist=other_nodes, node_size=1000, node_color="#6FA8C9", 
                           edgecolors="white", linewidths=2, alpha=0.7)

    # Dibujar Etiquetas
    # Etiquetas del Panel (Negritas)
    labels_panel = {n: n for n in panel_nodes}
    nx.draw_networkx_labels(G, pos, labels=labels_panel, font_size=11, font_color="white", font_weight="bold", font_family="sans-serif")
    
    # Etiquetas Secundarias
    labels_other = {n: n for n in other_nodes}
    nx.draw_networkx_labels(G, pos, labels=labels_other, font_size=9, font_color="#333333", font_weight="normal", font_family="sans-serif")

    # Quitar ejes
    plt.axis("off")
    plt.tight_layout()

    # Guardar con alta calidad
    plt.savefig(OUT_FILE, dpi=300, bbox_inches='tight', facecolor='#FAFAFA')
    print(f"Red guardada en: {OUT_FILE}")

if __name__ == "__main__":
    df = fetch_network_edges()
    if df is not None and not df.empty:
        draw_beautiful_network(df)
    else:
        print("No se pudieron obtener las interacciones.")

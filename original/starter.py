# ==============================================================================
# Starter Script: PCA & Clustering on Cranial Landmark Data (Google Colab)
# Use Case: Comparative morphometrics (e.g., Iho Eleru vs. African hominins)
# ==============================================================================

# 1. Install / verify core scientific & plotting libraries
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA
from sklearn.cluster import KMeans, AgglomerativeClustering
from sklearn.metrics import silhouette_score

# Set clean visual style
sns.set_theme(style="whitegrid", context="notebook")
plt.rcParams["figure.dpi"] = 120


# 2. Load real data OR generate synthetic 3D landmark feature vectors
# ------------------------------------------------------------------------------
# If you have a CSV where columns are Procrustes/3D landmark coordinates
# (e.g., x1, y1, z1, x2, y2, z2, ...) and metadata columns like 'specimen_id'
# and 'group_label', replace `build_synthetic_cranial_data()` with:
#   df = pd.read_csv("your_cranial_landmarks.csv")
#   feature_cols = [c for c in df.columns if c.startswith(("x", "y", "z", "pc"))]
# ------------------------------------------------------------------------------
def build_synthetic_cranial_data(n_landmarks: int = 24, seed: int = 42) -> pd.DataFrame:
    """
    Creates a synthetic dataset of flattened 3D cranial landmark coordinates
    (n_landmarks * 3 features) across comparative African hominin groups,
    including a specimen modeled as 'Iho_Eleru_1' showing mosaic traits.
    """
    rng = np.random.default_rng(seed)
    n_features = n_landmarks * 3

    groups = {
        "Archaic_Late_Pleistocene": {"count": 12, "center": 1.6, "scale": 0.45},
        "East_North_Africa_MSA_LSA": {"count": 18, "center": -0.7, "scale": 0.40},
        "West_Africa_LSA_Ref": {"count": 14, "center": -0.2, "scale": 0.38},
        "Holocene_Modern_Ref": {"count": 20, "center": -1.2, "scale": 0.35},
    }

    rows = []
    for group_name, cfg in groups.items():
        # Create structured group variation across landmark dimensions
        base_pattern = np.sin(np.linspace(0, np.pi * 3, n_features)) * cfg["center"]
        coords = base_pattern + rng.normal(0, cfg["scale"], size=(cfg["count"], n_features))

        for i in range(cfg["count"]):
            rows.append({
                "specimen_id": f"{group_name[:10]}_{i+1:02d}",
                "true_group": group_name,
                **{f"lm_{j+1:02d}_{ax}": coords[i, j * 3 + k]
                   for j in range(n_landmarks)
                   for k, ax in enumerate(["x", "y", "z"])}
            })

    # Add a target specimen representing Iho Eleru with intermediate/mosaic traits
    # (partly aligned with archaic/robust traits on some axes, modern/LSA on others)
    archaic_vec = np.sin(np.linspace(0, np.pi * 3, n_features)) * 1.6
    modern_vec = np.sin(np.linspace(0, np.pi * 3, n_features)) * -1.2
    mosaic_vec = 0.55 * archaic_vec + 0.45 * modern_vec + rng.normal(0, 0.25, size=n_features)

    rows.append({
        "specimen_id": "Iho_Eleru_1",
        "true_group": "Target_Iho_Eleru",
        **{f"lm_{j+1:02d}_{ax}": mosaic_vec[j * 3 + k]
           for j in range(n_landmarks)
           for k, ax in enumerate(["x", "y", "z"])}
    })

    return pd.DataFrame(rows)


df = build_synthetic_cranial_data(n_landmarks=24, seed=42)
feature_cols = [col for col in df.columns if col.startswith("lm_")]

print(f"Loaded {len(df)} specimens across {len(feature_cols)} landmark dimensions.")
print(df[["specimen_id", "true_group"]].tail(5))


# 3. Standardize features & run Principal Component Analysis (PCA)
# ------------------------------------------------------------------------------
scaler = StandardScaler()
X_scaled = scaler.fit_transform(df[feature_cols])

pca = PCA(n_components=min(10, len(feature_cols)), random_state=42)
X_pca = pca.fit_transform(X_scaled)

explained_var = pca.explained_variance_ratio_ * 100
cum_var = np.cumsum(explained_var)

df["PC1"] = X_pca[:, 0]
df["PC2"] = X_pca[:, 1]
df["PC3"] = X_pca[:, 2]

print("\nExplained variance (%):")
for idx in range(5):
    print(f"  PC{idx+1}: {explained_var[idx]:.2f}% (Cumulative: {cum_var[idx]:.2f}%)")


# 4. Clustering on top PCs (e.g., first 5 PCs capturing major shape variance)
# ------------------------------------------------------------------------------
n_pcs_for_clustering = 5
X_cluster = X_pca[:, :n_pcs_for_clustering]

# Check silhouette scores across k = 2..6 to guide cluster selection
print("\nK-Means silhouette scores by k:")
scores = {}
for k in range(2, 7):
    km = KMeans(n_clusters=k, n_init=20, random_state=42)
    labels = km.fit_predict(X_cluster)
    score = silhouette_score(X_cluster, labels)
    scores[k] = score
    print(f"  k={k}: silhouette = {score:.3f}")

best_k = max(scores, key=scores.get)
kmeans = KMeans(n_clusters=best_k, n_init=20, random_state=42)
df["kmeans_cluster"] = kmeans.fit_predict(X_cluster)

agg = AgglomerativeClustering(n_clusters=best_k, linkage="ward")
df["agg_cluster"] = agg.fit_predict(X_cluster)

print("\nIho Eleru placement:")
print(df[df["specimen_id"] == "Iho_Eleru_1"][
    ["specimen_id", "PC1", "PC2", "kmeans_cluster", "agg_cluster"]
])


# 5. Visualization: PCA Scatter (by group) + K-Means Clusters + Scree Plot
# ------------------------------------------------------------------------------
fig, axes = plt.subplots(1, 3, figsize=(18, 5.2))

# Panel A: PC1 vs PC2 colored by comparative group, highlighting Iho Eleru
ref_df = df[df["specimen_id"] != "Iho_Eleru_1"]
target_df = df[df["specimen_id"] == "Iho_Eleru_1"]

sns.scatterplot(
    data=ref_df,
    x="PC1",
    y="PC2",
    hue="true_group",
    s=70,
    alpha=0.85,
    ax=axes[0]
)
axes[0].scatter(
    target_df["PC1"],
    target_df["PC2"],
    color="black",
    marker="*",
    s=280,
    zorder=10,
    label="Iho_Eleru_1 (Target)"
)
axes[0].set_title("PCA: Comparative Groups & Iho Eleru")
axes[0].set_xlabel(f"PC1 ({explained_var[0]:.1f}% variance)")
axes[0].set_ylabel(f"PC2 ({explained_var[1]:.1f}% variance)")
axes[0].legend(fontsize=8, loc="best")

# Panel B: PC1 vs PC2 colored by K-Means clusters
sns.scatterplot(
    data=ref_df,
    x="PC1",
    y="PC2",
    hue="kmeans_cluster",
    palette="Set2",
    s=70,
    alpha=0.9,
    ax=axes[1]
)
axes[1].scatter(
    target_df["PC1"],
    target_df["PC2"],
    color="crimson",
    marker="D",
    s=130,
    edgecolor="black",
    zorder=10,
    label="Iho_Eleru_1"
)
axes[1].set_title(f"K-Means Clustering (k={best_k})")
axes[1].set_xlabel(f"PC1 ({explained_var[0]:.1f}% variance)")
axes[1].set_ylabel(f"PC2 ({explained_var[1]:.1f}% variance)")
axes[1].legend(fontsize=8, loc="best")

# Panel C: Scree / Cumulative Variance Plot
pcs_axis = np.arange(1, len(explained_var) + 1)
axes[2].bar(pcs_axis, explained_var, alpha=0.75, label="Individual PC %")
axes[2].plot(pcs_axis, cum_var, color="navy", marker="o", label="Cumulative %")
axes[2].set_title("PCA Explained Variance")
axes[2].set_xlabel("Principal Component")
axes[2].set_ylabel("Variance Explained (%)")
axes[2].set_xticks(pcs_axis)
axes[2].legend(fontsize=8, loc="best")

plt.tight_layout()
plt.show()
# ==============================================================================
# Updated Starter Script: GPA + Centroid Size + PCA + Clustering (Google Colab)
# Use Case: 3D Cranial Morphometrics (e.g., Iho Eleru vs. African hominins)
# ==============================================================================

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

from sklearn.decomposition import PCA
from sklearn.cluster import KMeans, AgglomerativeClustering
from sklearn.metrics import silhouette_score

sns.set_theme(style="whitegrid", context="notebook")
plt.rcParams["figure.dpi"] = 120


# 1. Generalized Procrustes Analysis (GPA) & Centroid Size Functions
# ------------------------------------------------------------------------------
def compute_centroid_size(coords_3d: np.ndarray) -> float:
    """
    Computes centroid size for a single landmark configuration of shape (k, 3):
    CS = sqrt( sum( ||x_i - centroid||^2 ) ).
    """
    centroid = coords_3d.mean(axis=0, keepdims=True)
    return float(np.linalg.norm(coords_3d - centroid, ord="fro"))


def center_and_scale_single(coords_3d: np.ndarray) -> tuple[np.ndarray, float]:
    """Centers landmark configuration at origin and scales to unit Frobenius norm."""
    cs = compute_centroid_size(coords_3d)
    if cs == 0:
        raise ValueError("Centroid size is zero; landmarks are degenerate.")
    centered = coords_3d - coords_3d.mean(axis=0, keepdims=True)
    scaled = centered / cs
    return scaled, cs


def align_pair_kabsch(mobile: np.ndarray, target: np.ndarray) -> np.ndarray:
    """
    Finds optimal rotation matrix R (proper rotation, det(R) = +1) aligning
    unit-centered `mobile` (k, 3) to `target` (k, 3) via SVD (Kabsch algorithm).
    """
    H = mobile.T @ target
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    if d == 0:
        d = 1.0
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    return mobile @ R.T


def run_gpa(
    landmarks_3d: np.ndarray,
    max_iter: int = 50,
    tol: float = 1e-7,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Runs Generalized Procrustes Analysis on an array of shape (n_specimens, k, 3).

    Returns:
      aligned_coords: (n_specimens, k, 3) Procrustes-aligned shape coordinates
      mean_shape: (k, 3) consensus mean configuration
      centroid_sizes: (n_specimens,) original centroid sizes before scaling
    """
    n_specimens, _, _ = landmarks_3d.shape
    centroid_sizes = np.zeros(n_specimens, dtype=float)
    scaled_shapes = np.zeros_like(landmarks_3d, dtype=float)

    for i in range(n_specimens):
        scaled_shapes[i], centroid_sizes[i] = center_and_scale_single(landmarks_3d[i])

    # Initialize reference with first specimen, then iteratively align to mean shape
    mean_shape = scaled_shapes[0].copy()
    aligned = scaled_shapes.copy()

    for _ in range(max_iter):
        prev_mean = mean_shape.copy()
        for i in range(n_specimens):
            aligned[i] = align_pair_kabsch(scaled_shapes[i], mean_shape)

        new_mean = aligned.mean(axis=0)
        new_mean, _ = center_and_scale_single(new_mean)
        # Re-align each specimen to updated mean shape
        for i in range(n_specimens):
            aligned[i] = align_pair_kabsch(aligned[i], new_mean)

        mean_shape = new_mean
        diff = np.linalg.norm(mean_shape - prev_mean)
        if diff < tol:
            break

    return aligned, mean_shape, centroid_sizes


# 2. Generate Synthetic 3D Cranial Landmarks (with Size + Pose + Shape variation)
# ------------------------------------------------------------------------------
# If loading from a CSV with columns lm_01_x, lm_01_y, lm_01_z, ..., reshape to
# (n_specimens, n_landmarks, 3) and extract specimen_id / true_group columns.
def build_synthetic_cranial_3d(n_landmarks: int = 24, seed: int = 42):
    rng = np.random.default_rng(seed)

    # Base 3D cranial-like point cloud (ellipsoidal/vault + facial projection)
    t = np.linspace(0, np.pi, n_landmarks)
    base_shape = np.column_stack([
        np.cos(t) * 1.4,
        np.sin(t) * 1.0,
        np.sin(2 * t) * 0.65,
    ])

    groups = {
        "Archaic_Late_Pleistocene": {"count": 12, "shape_shift": 0.22, "cs_mean": 145.0, "cs_sd": 10.0},
        "East_North_Africa_MSA_LSA": {"count": 18, "shape_shift": -0.10, "cs_mean": 134.0, "cs_sd": 8.0},
        "West_Africa_LSA_Ref": {"count": 14, "shape_shift": -0.04, "cs_mean": 130.0, "cs_sd": 7.5},
        "Holocene_Modern_Ref": {"count": 20, "shape_shift": -0.16, "cs_mean": 126.0, "cs_sd": 7.0},
    }

    records = []
    coords_list = []

    def random_rotation_matrix():
        # Random 3D rotation via QR decomposition
        A = rng.normal(size=(3, 3))
        Q, R = np.linalg.qr(A)
        Q = Q @ np.diag(np.sign(np.diag(R)))
        if np.linalg.det(Q) < 0:
            Q[:, 0] = -Q[:, 0]
        return Q

    for grp, cfg in groups.items():
        for i in range(cfg["count"]):
            # Shape difference + random 3D rotation + random scale + translation
            shape_mod = base_shape + cfg["shape_shift"] * np.column_stack([
                np.cos(2 * t),
                np.sin(t),
                np.cos(t),
            ]) + rng.normal(0, 0.04, size=(n_landmarks, 3))

            cs_target = max(50.0, rng.normal(cfg["cs_mean"], cfg["cs_sd"]))
            # Scale raw coordinates before GPA so centroid size equals cs_target
            raw_scaled = (shape_mod - shape_mod.mean(axis=0)) / np.linalg.norm(
                shape_mod - shape_mod.mean(axis=0), ord="fro"
            ) * cs_target

            rot = random_rotation_matrix()
            translation = rng.normal(0, 25.0, size=(1, 3))
            raw_posed = raw_scaled @ rot.T + translation

            coords_list.append(raw_posed)
            records.append({
                "specimen_id": f"{grp[:10]}_{i+1:02d}",
                "true_group": grp,
            })

    # Target specimen: Iho_Eleru_1 with mosaic shape & intermediate centroid size
    archaic_mod = base_shape + 0.22 * np.column_stack([np.cos(2 * t), np.sin(t), np.cos(t)])
    modern_mod = base_shape - 0.16 * np.column_stack([np.cos(2 * t), np.sin(t), np.cos(t)])
    mosaic_shape = 0.55 * archaic_mod + 0.45 * modern_mod + rng.normal(0, 0.03, size=(n_landmarks, 3))
    cs_target = 136.0
    raw_mosaic = (mosaic_shape - mosaic_shape.mean(axis=0)) / np.linalg.norm(
        mosaic_shape - mosaic_shape.mean(axis=0), ord="fro"
    ) * cs_target
    raw_mosaic = raw_mosaic @ random_rotation_matrix().T + rng.normal(0, 25.0, size=(1, 3))

    coords_list.append(raw_mosaic)
    records.append({
        "specimen_id": "Iho_Eleru_1",
        "true_group": "Target_Iho_Eleru",
    })

    meta_df = pd.DataFrame(records)
    raw_3d = np.stack(coords_list, axis=0)  # (N, k, 3)
    return meta_df, raw_3d


meta_df, raw_3d = build_synthetic_cranial_3d(n_landmarks=24, seed=42)


# 3. Run GPA & Attach Centroid Size
# ------------------------------------------------------------------------------
aligned_3d, mean_shape_3d, centroid_sizes = run_gpa(raw_3d)
meta_df["centroid_size"] = centroid_sizes
meta_df["log_centroid_size"] = np.log(centroid_sizes)

# Flatten aligned 3D landmarks into shape (N, k*3) for PCA
X_procrustes = aligned_3d.reshape(aligned_3d.shape[0], -1)


# 4. Run PCA on Procrustes-Aligned Shape Coordinates
# ------------------------------------------------------------------------------
n_pcs = min(10, X_procrustes.shape[1], X_procrustes.shape[0] - 1)
pca = PCA(n_components=n_pcs, random_state=42)
X_pca = pca.fit_transform(X_procrustes)

explained_var = pca.explained_variance_ratio_ * 100
cum_var = np.cumsum(explained_var)

meta_df["PC1"] = X_pca[:, 0]
meta_df["PC2"] = X_pca[:, 1]
meta_df["PC3"] = X_pca[:, 2]

print("Explained variance (%) after GPA:")
for idx in range(5):
    print(f"  PC{idx+1}: {explained_var[idx]:.2f}% (Cumulative: {cum_var[idx]:.2f}%)")


# 5. Clustering on Leading Shape PCs
# ------------------------------------------------------------------------------
n_cluster_pcs = 5
X_cluster = X_pca[:, :n_cluster_pcs]

scores = {}
for k in range(2, 7):
    km = KMeans(n_clusters=k, n_init=20, random_state=42)
    labels = km.fit_predict(X_cluster)
    scores[k] = silhouette_score(X_cluster, labels)

best_k = max(scores, key=scores.get)
meta_df["kmeans_cluster"] = KMeans(n_clusters=best_k, n_init=20, random_state=42).fit_predict(X_cluster)
meta_df["agg_cluster"] = AgglomerativeClustering(n_clusters=best_k, linkage="ward").fit_predict(X_cluster)

print("\nIho Eleru summary (Centroid Size, PCs, Clusters):")
print(meta_df[meta_df["specimen_id"] == "Iho_Eleru_1"][
    ["specimen_id", "centroid_size", "log_centroid_size", "PC1", "PC2", "kmeans_cluster", "agg_cluster"]
])


# 6. Visualizations: GPA Shape PCA, Centroid Size vs. PC1, and Clusters
# ------------------------------------------------------------------------------
fig, axes = plt.subplots(1, 3, figsize=(18, 5.2))

ref_df = meta_df[meta_df["specimen_id"] != "Iho_Eleru_1"]
target_df = meta_df[meta_df["specimen_id"] == "Iho_Eleru_1"]

# Panel A: Shape PCA (PC1 vs PC2)
sns.scatterplot(data=ref_df, x="PC1", y="PC2", hue="true_group", s=70, alpha=0.85, ax=axes[0])
axes[0].scatter(
    target_df["PC1"], target_df["PC2"],
    color="black", marker="*", s=280, zorder=10, label="Iho_Eleru_1"
)
axes[0].set_title("GPA Shape Space (PC1 vs PC2)")
axes[0].set_xlabel(f"PC1 ({explained_var[0]:.1f}% var)")
axes[0].set_ylabel(f"PC2 ({explained_var[1]:.1f}% var)")
axes[0].legend(fontsize=8, loc="best")

# Panel B: Log Centroid Size vs PC1 (allometry check)
sns.scatterplot(
    data=ref_df, x="log_centroid_size", y="PC1",
    hue="true_group", s=70, alpha=0.85, legend=False, ax=axes[1]
)
axes[1].scatter(
    target_df["log_centroid_size"], target_df["PC1"],
    color="black", marker="*", s=280, zorder=10, label="Iho_Eleru_1"
)
axes[1].set_title("Size vs. Shape (Log Centroid Size vs PC1)")
axes[1].set_xlabel("Log(Centroid Size)")
axes[1].set_ylabel(f"PC1 ({explained_var[0]:.1f}% var)")

# Panel C: K-Means Clusters on Shape PCs
sns.scatterplot(
    data=ref_df, x="PC1", y="PC2",
    hue="kmeans_cluster", palette="Set2", s=70, alpha=0.9, ax=axes[2]
)
axes[2].scatter(
    target_df["PC1"], target_df["PC2"],
    color="crimson", marker="D", s=130, edgecolor="black", zorder=10, label="Iho_Eleru_1"
)
axes[2].set_title(f"K-Means Shape Clusters (k={best_k})")
axes[2].set_xlabel(f"PC1 ({explained_var[0]:.1f}% var)")
axes[2].set_ylabel(f"PC2 ({explained_var[1]:.1f}% var)")
axes[2].legend(fontsize=8, loc="best")

plt.tight_layout()
plt.show()
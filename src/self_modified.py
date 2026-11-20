"""
===============================================================================
STEP 18 - IMPROVED SGAPC  (Sparse Gene-Attention Prototype Classifier)
===============================================================================

Fixes applied vs. previous crash:
  * Empty datasets (e.g. GSE6834 with 0 genes) are now SKIPPED at load time.
  * Gene columns are NaN-free immediately after concat (fillna 0.0).
  * Per-dataset z-score computed on cleaned data only.
  * Sanity check that Xtr / Xte contain no NaN or Inf BEFORE training.
  * Training loop aborts early with a clear message if loss becomes non-finite.

Improvements vs. original SGAPC (kept from previous version):
  * Per-dataset z-score (train-only stats) -> removes cross-cohort shift.
  * Learnable temperature.
  * Class-weighted CE + label smoothing.
  * AdamW + cosine annealing LR.
  * Gaussian input-noise augmentation.
  * Dataset-aware CV stratification.
  * Optimal decision threshold from pooled CV predictions.
  * Fold-model ensemble for test prediction.
===============================================================================
"""

# =============================================================================
# IMPORTS
# =============================================================================

import os
import warnings

warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd

import torch
import torch.nn as nn
import torch.nn.functional as F

from sklearn.base import BaseEstimator, ClassifierMixin
from sklearn.model_selection import train_test_split, StratifiedKFold
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score, accuracy_score, f1_score, confusion_matrix

# =============================================================================
# CONFIGURATION
# =============================================================================

BASE = r"D:\Alzheimer"
MAPPED_DIR = os.path.join(BASE, "outputs", "03b_mapped_genes")
LABELS_FILE = os.path.join(BASE, "data", "labels.csv")
OUTPUT_DIR = os.path.join(BASE, "outputs", "18_deep_learning_results")
os.makedirs(OUTPUT_DIR, exist_ok=True)

SEED = 42
TEST_SIZE = 0.20
N_SPLITS = 5
EPOCHS = 150
LEARNING_RATE = 1e-3
BATCH_SIZE = 32
TEMPERATURE = 0.5
WEIGHT_DECAY = 1e-4
LABEL_SMOOTHING = 0.05
NOISE_STD = 0.05

SPARSITY_LAMBDA = 5e-4
CORRELATION_LAMBDA = 5e-4
SEPARATION_LAMBDA = 1e-2

N_TOP_GENES = 10
GENE_THRESHOLD = 0.50
MAX_CORR_GENES = 3000

# =============================================================================
# REPRODUCIBILITY
# =============================================================================

np.random.seed(SEED)
torch.manual_seed(SEED)
if torch.cuda.is_available():
    torch.cuda.manual_seed_all(SEED)

torch.backends.cudnn.deterministic = True
torch.backends.cudnn.benchmark = False

DEVICE = torch.device("cuda" if torch.cuda.is_available() else "cpu")

# =============================================================================
# HEADER
# =============================================================================

print("=" * 80)
print("STEP 18 - IMPROVED SGAPC")
print("SPARSE GENE-ATTENTION PROTOTYPE CLASSIFIER")
print("=" * 80)
print()
print(f"Device                  : {DEVICE}")
print(f"Data directory          : {MAPPED_DIR}")
print(f"Labels file             : {LABELS_FILE}")
print(f"Seed                    : {SEED}")
print(f"Test size               : {TEST_SIZE}")
print(f"CV folds                : {N_SPLITS}")
print(f"Epochs                  : {EPOCHS}")
print(f"Learning rate           : {LEARNING_RATE}")
print(f"Batch size              : {BATCH_SIZE}")
print(f"Weight decay            : {WEIGHT_DECAY}")
print(f"Label smoothing         : {LABEL_SMOOTHING}")
print(f"Noise augmentation      : {NOISE_STD}")
print(f"Sparsity lambda         : {SPARSITY_LAMBDA}")
print(f"Correlation lambda      : {CORRELATION_LAMBDA}")
print(f"Separation lambda       : {SEPARATION_LAMBDA}")
print(f"Final genes             : {N_TOP_GENES}")

# =============================================================================
# LOAD DATA
# =============================================================================

print()
print("=" * 80)
print("LOADING DATA")
print("=" * 80)

if not os.path.exists(MAPPED_DIR):
    raise FileNotFoundError(f"\nMapped directory not found:\n{MAPPED_DIR}")

mapped_files = [
    f for f in os.listdir(MAPPED_DIR) if f.endswith("_mapped_expression.csv")
]
print(f"\nFound {len(mapped_files)} mapped expression files")

if len(mapped_files) == 0:
    raise FileNotFoundError(f"\nNo mapped expression files found in:\n{MAPPED_DIR}")

if not os.path.exists(LABELS_FILE):
    raise FileNotFoundError(f"\nLabels file not found:\n{LABELS_FILE}")

labels_df = pd.read_csv(LABELS_FILE)
print(f"Loaded labels: {len(labels_df)} samples")

# =============================================================================
# COMBINE ALL MAPPED DATASETS  (PATCH: skip empty, fill NaN)
# =============================================================================

print()
print("=" * 80)
print("COMBINING MAPPED DATASETS")
print("=" * 80)

all_data = []
skipped_datasets = []

for f in mapped_files:
    gse_id = f.replace("_mapped_expression.csv", "")
    print(f"\nLoading {gse_id}...")

    df = pd.read_csv(os.path.join(MAPPED_DIR, f), index_col=0)
    print(f"  Shape: {df.shape[0]} genes, {df.shape[1]} samples")

    # PATCH: skip datasets with no genes (e.g. GSE6834)
    if df.shape[0] == 0:
        print(f"  WARNING: {gse_id} has 0 genes — SKIPPING")
        skipped_datasets.append(gse_id)
        continue

    df_t = df.T
    sample_ids = df_t.index.tolist()

    gse_labels = labels_df[labels_df["gse_id"] == gse_id].copy()

    gse_labels["sample_id_clean"] = (
        gse_labels["sample_id"]
        .astype(str)
        .str.replace('"', "")
        .str.replace("'", "")
        .str.strip()
    )

    df_t["label"] = df_t.index.map(
        lambda x: (
            gse_labels[
                gse_labels["sample_id_clean"]
                == str(x).replace('"', "").replace("'", "").strip()
            ]["label"].values[0]
            if str(x).replace('"', "").replace("'", "").strip()
            in gse_labels["sample_id_clean"].values
            else np.nan
        )
    )
    df_t["dataset"] = gse_id
    df_t["sample_id"] = df_t.index
    df_t = df_t.dropna(subset=["label"])
    print(f"  Samples with labels: {len(df_t)}")

    if len(df_t) == 0:
        print(f"  WARNING: {gse_id} has 0 labelled samples — SKIPPING")
        skipped_datasets.append(gse_id)
        continue

    all_data.append(df_t)

if len(all_data) == 0:
    raise RuntimeError("No usable datasets after filtering.")

combined_df = pd.concat(all_data, ignore_index=False)

META = ["sample_id", "label", "dataset"]
gene_cols = [c for c in combined_df.columns if c not in META]

# PATCH: fill any remaining NaN in gene columns (from concat of heterogeneous sets)
n_nan = int(combined_df[gene_cols].isna().sum().sum())
if n_nan > 0:
    combined_df[gene_cols] = combined_df[gene_cols].fillna(0.0)
print(f"\nFilled {n_nan:,} NaN gene values with 0.0")

print(f"\nCombined dataset:")
print(f"  Samples: {len(combined_df)}")
print(f"  Genes: {len(gene_cols)}")
print(f"  Datasets kept: {combined_df['dataset'].nunique()}")
if skipped_datasets:
    print(f"  Datasets skipped: {skipped_datasets}")
print(f"  Alzheimer: {sum(combined_df['label'] == 1)}")
print(f"  Control: {sum(combined_df['label'] == 0)}")

# =============================================================================
# PREPARE FEATURES AND LABELS
# =============================================================================

print()
print("=" * 80)
print("PREPARING FEATURES AND LABELS")
print("=" * 80)

X = combined_df[gene_cols].values.astype(np.float32)
y = combined_df["label"].values.astype(int)
X = np.nan_to_num(X, nan=0.0, posinf=0.0, neginf=0.0)
genes = gene_cols

# PATCH: explicit sanity check
assert np.isfinite(X).all(), "X contains non-finite values after cleaning!"

print(f"Expression matrix: {X.shape}")
print(f"Labels: {y.shape}")
print(f"Genes: {len(genes)}")

unique_labels = sorted(np.unique(y))
if not set(unique_labels).issubset({0, 1}):
    raise ValueError("Label column must contain only 0 and 1.")
if len(unique_labels) != 2:
    raise ValueError("Both Alzheimer (1) and Control (0) classes are required.")
print("Classes: 0 (Control), 1 (Alzheimer)")

# =============================================================================
# DATA SUMMARY
# =============================================================================

print()
print("=" * 80)
print("DATA SUMMARY")
print("=" * 80)
print()
print(f"Samples                 : {len(combined_df):,}")
print(f"Genes                   : {len(genes):,}")
print(f"Alzheimer               : {(y == 1).sum():,}")
print(f"Control                 : {(y == 0).sum():,}")
print(f"Datasets                : {combined_df['dataset'].nunique():,}")

# =============================================================================
# TRAIN / TEST SPLIT
# =============================================================================

print()
print("=" * 80)
print("CREATING INDEPENDENT TEST SET")
print("=" * 80)

indices = np.arange(len(combined_df))
strata = combined_df["dataset"].astype(str) + "_" + combined_df["label"].astype(str)

try:
    tr, te = train_test_split(
        indices, test_size=TEST_SIZE, random_state=SEED, stratify=strata
    )
    split_method = "dataset + diagnosis stratification"
except ValueError:
    print("WARNING: dataset + diagnosis stratification failed.")
    print("Using diagnosis-only stratification.")
    tr, te = train_test_split(
        indices, test_size=TEST_SIZE, random_state=SEED, stratify=y
    )
    split_method = "diagnosis stratification"

print()
print(f"Split method            : {split_method}")
print(f"Training samples        : {len(tr):,}")
print(f"Independent test        : {len(te):,}")

# =============================================================================
# PER-DATASET Z-SCORE NORMALIZATION  (train-only stats, PATCHED)
# =============================================================================

print()
print("=" * 80)
print("PER-DATASET NORMALIZATION  (train-only statistics)")
print("=" * 80)

train_df = combined_df.iloc[tr]
test_df = combined_df.iloc[te]

dataset_stats = {}
for ds in train_df["dataset"].unique():
    mask = (train_df["dataset"] == ds).values
    subset = train_df.loc[mask, gene_cols].values.astype(np.float32)
    # PATCH: guarantee finite stats even for small / edge datasets
    subset = np.nan_to_num(subset, nan=0.0, posinf=0.0, neginf=0.0)
    mean = subset.mean(axis=0)
    std = subset.std(axis=0)
    std = np.where(np.isfinite(std) & (std > 1e-8), std, 1.0)
    mean = np.where(np.isfinite(mean), mean, 0.0)
    dataset_stats[ds] = {"mean": mean.astype(np.float32), "std": std.astype(np.float32)}
    print(f"  {ds}: n_train={int(mask.sum()):,}")

Xtr_raw = X[tr].copy()
for ds, stats in dataset_stats.items():
    mask = (train_df["dataset"] == ds).values
    Xtr_raw[mask] = (Xtr_raw[mask] - stats["mean"]) / stats["std"]

Xte_raw = X[te].copy()
for ds, stats in dataset_stats.items():
    mask = (test_df["dataset"] == ds).values
    if mask.sum() > 0:
        Xte_raw[mask] = (Xte_raw[mask] - stats["mean"]) / stats["std"]

# PATCH: final NaN/inf guard
Xtr_raw = np.nan_to_num(Xtr_raw, nan=0.0, posinf=0.0, neginf=0.0)
Xte_raw = np.nan_to_num(Xte_raw, nan=0.0, posinf=0.0, neginf=0.0)

assert np.isfinite(Xtr_raw).all(), "Xtr contains non-finite values after normalization!"
assert np.isfinite(Xte_raw).all(), "Xte contains non-finite values after normalization!"

Xtr = Xtr_raw
Xte = Xte_raw
ytr = y[tr]
yte = y[te]

print("\nPer-dataset normalization applied to train and test.")

# =============================================================================
# CORRELATION GRAPH FUNCTION
# =============================================================================


def build_gene_correlation_matrix(X_train, max_genes=MAX_CORR_GENES):
    n_samples, n_genes = X_train.shape
    if n_genes <= max_genes:
        selected_indices = np.arange(n_genes)
    else:
        variances = np.var(X_train, axis=0)
        selected_indices = np.argsort(variances)[-max_genes:]

    X_graph = X_train[:, selected_indices]
    corr = np.corrcoef(X_graph, rowvar=False)
    corr = np.nan_to_num(corr, nan=0.0, posinf=0.0, neginf=0.0)
    corr = np.abs(corr)
    np.fill_diagonal(corr, 0.0)
    degree = np.sum(corr, axis=1)
    degree = np.maximum(degree, 1e-8)
    D_inv_sqrt = np.diag(1.0 / np.sqrt(degree))
    adjacency = D_inv_sqrt @ corr @ D_inv_sqrt
    return (selected_indices, adjacency.astype(np.float32))


# =============================================================================
# NEURAL NETWORK - SGAPCNetwork  (learnable temperature)
# =============================================================================


class SGAPCNetwork(nn.Module):
    """Sparse Gene-Attention Prototype Classifier."""

    def __init__(self, num_features, num_classes=2, temperature=0.5):
        super().__init__()
        self.num_features = num_features
        self.num_classes = num_classes
        self.gene_logits = nn.Parameter(torch.zeros(num_features))
        self.prototypes = nn.Parameter(torch.randn(num_classes, num_features) * 0.02)
        self.log_temperature = nn.Parameter(torch.tensor(float(temperature)).log())

    def gene_attention(self):
        return torch.sigmoid(self.gene_logits)

    def forward(self, X):
        attention = self.gene_attention()
        X_weighted = X * attention
        prototypes_weighted = self.prototypes * attention.unsqueeze(0)

        X_norm = F.normalize(X_weighted, p=2, dim=1)
        prototype_norm = F.normalize(prototypes_weighted, p=2, dim=1)

        similarity = torch.mm(X_norm, prototype_norm.T)
        temp = self.log_temperature.exp().clamp(min=0.05, max=10.0)
        logits = similarity / temp
        return logits, attention


# =============================================================================
# SKLEARN WRAPPER - SGAPCClassifier
# =============================================================================


class SGAPCClassifier(BaseEstimator, ClassifierMixin):
    _estimator_type = "classifier"

    def __init__(
        self,
        epochs=150,
        lr=1e-3,
        batch_size=32,
        temperature=0.5,
        sparsity_lambda=5e-4,
        correlation_lambda=5e-4,
        separation_lambda=1e-2,
        weight_decay=1e-4,
        label_smoothing=0.05,
        noise_std=0.05,
        random_state=42,
        correlation_indices=None,
        correlation_matrix=None,
    ):
        self.epochs = epochs
        self.lr = lr
        self.batch_size = batch_size
        self.temperature = temperature
        self.sparsity_lambda = sparsity_lambda
        self.correlation_lambda = correlation_lambda
        self.separation_lambda = separation_lambda
        self.weight_decay = weight_decay
        self.label_smoothing = label_smoothing
        self.noise_std = noise_std
        self.random_state = random_state
        self.correlation_indices = correlation_indices
        self.correlation_matrix = correlation_matrix

    def fit(self, X, y):
        X = np.asarray(X, dtype=np.float32)
        y = np.asarray(y, dtype=np.int64)

        if not np.isfinite(X).all():
            raise ValueError("SGAPCClassifier.fit received non-finite X.")

        np.random.seed(self.random_state)
        torch.manual_seed(self.random_state)
        if torch.cuda.is_available():
            torch.cuda.manual_seed_all(self.random_state)

        self.classes_ = np.array(sorted(np.unique(y)))
        if len(self.classes_) != 2:
            raise ValueError("SGAPC requires exactly two classes.")

        n_total = len(y)
        n_c0 = int((y == 0).sum())
        n_c1 = int((y == 1).sum())
        w0 = n_total / (2.0 * max(n_c0, 1))
        w1 = n_total / (2.0 * max(n_c1, 1))
        class_weights = torch.tensor([w0, w1], dtype=torch.float32, device=DEVICE)

        self.scaler_ = StandardScaler()
        X_scaled = self.scaler_.fit_transform(X).astype(np.float32)
        X_scaled = np.nan_to_num(X_scaled, nan=0.0, posinf=0.0, neginf=0.0)

        if self.correlation_indices is not None and self.correlation_matrix is not None:
            graph_indices = np.asarray(self.correlation_indices)
            graph_matrix = np.asarray(self.correlation_matrix)
        else:
            graph_indices, graph_matrix = build_gene_correlation_matrix(X_scaled)

        self.correlation_indices_ = graph_indices
        self.correlation_matrix_ = graph_matrix

        X_tensor = torch.tensor(X_scaled, dtype=torch.float32, device=DEVICE)
        y_tensor = torch.tensor(y, dtype=torch.long, device=DEVICE)

        self.model_ = SGAPCNetwork(
            num_features=X.shape[1],
            num_classes=2,
            temperature=self.temperature,
        ).to(DEVICE)

        with torch.no_grad():
            for ci, cv in enumerate(self.classes_):
                m = y_tensor == int(cv)
                if torch.any(m):
                    self.model_.prototypes[ci].copy_(X_tensor[m].mean(dim=0))

        optimizer = torch.optim.AdamW(
            self.model_.parameters(), lr=self.lr, weight_decay=self.weight_decay
        )
        scheduler = torch.optim.lr_scheduler.CosineAnnealingLR(
            optimizer, T_max=self.epochs, eta_min=1e-5
        )
        criterion = nn.CrossEntropyLoss(
            weight=class_weights, label_smoothing=self.label_smoothing
        )

        graph_tensor = torch.tensor(
            self.correlation_matrix_, dtype=torch.float32, device=DEVICE
        )
        graph_indices_tensor = torch.tensor(
            self.correlation_indices_, dtype=torch.long, device=DEVICE
        )

        self.model_.train()
        n_samples = X_scaled.shape[0]

        for epoch in range(self.epochs):
            perm = torch.randperm(n_samples, device=DEVICE)
            epoch_loss = 0.0
            non_finite = False

            for start in range(0, n_samples, self.batch_size):
                b_idx = perm[start : start + self.batch_size]
                b_X = X_tensor[b_idx]
                b_y = y_tensor[b_idx]

                if self.noise_std > 0:
                    b_X = b_X + torch.randn_like(b_X) * self.noise_std

                optimizer.zero_grad()
                logits, attention = self.model_(b_X)

                cls_loss = criterion(logits, b_y)
                sparse_loss = torch.mean(attention)

                graph_attn = attention[graph_indices_tensor]
                diff = graph_attn.unsqueeze(0) - graph_attn.unsqueeze(1)
                corr_loss = torch.mean(graph_tensor * diff.pow(2))

                nrm_proto = F.normalize(self.model_.prototypes, p=2, dim=1)
                proto_sim = torch.sum(nrm_proto[0] * nrm_proto[1])
                sep_loss = proto_sim.pow(2)

                total_loss = (
                    cls_loss
                    + self.sparsity_lambda * sparse_loss
                    + self.correlation_lambda * corr_loss
                    + self.separation_lambda * sep_loss
                )

                if not torch.isfinite(total_loss):
                    print(
                        f"      [ABORT] Non-finite loss at epoch {epoch + 1} "
                        f"batch {start // self.batch_size} — stopping."
                    )
                    non_finite = True
                    break

                total_loss.backward()
                torch.nn.utils.clip_grad_norm_(self.model_.parameters(), max_norm=5.0)
                optimizer.step()
                epoch_loss += float(total_loss.detach().cpu().item())

            scheduler.step()

            if non_finite:
                break

            if epoch == 0 or (epoch + 1) % 30 == 0 or epoch == self.epochs - 1:
                with torch.no_grad():
                    self.model_.eval()
                    train_logits, _ = self.model_(X_tensor)
                    train_p = (
                        F.softmax(train_logits, dim=1)[:, 1].detach().cpu().numpy()
                    )
                    try:
                        train_auc = roc_auc_score(y, train_p)
                    except Exception:
                        train_auc = np.nan
                    cur_att = self.model_.gene_attention().detach().cpu().numpy()
                    n_active = int(np.sum(cur_att >= GENE_THRESHOLD))
                    self.model_.train()
                print(
                    f"      Epoch {epoch + 1:3d}/{self.epochs} | "
                    f"Loss={epoch_loss:.4f} | "
                    f"Train AUC={train_auc:.4f} | "
                    f"Active genes={n_active:,}"
                )

        self.model_.eval()
        with torch.no_grad():
            att = self.model_.gene_attention().detach().cpu().numpy()
        att = np.nan_to_num(att, nan=0.0, posinf=0.0, neginf=0.0)
        self.gene_importance_ = att
        self.feature_importances_ = att
        return self

    def predict_proba(self, X):
        X = np.asarray(X, dtype=np.float32)
        X = np.nan_to_num(X, nan=0.0, posinf=0.0, neginf=0.0)
        Xs = self.scaler_.transform(X).astype(np.float32)
        Xs = np.nan_to_num(Xs, nan=0.0, posinf=0.0, neginf=0.0)
        Xt = torch.tensor(Xs, dtype=torch.float32, device=DEVICE)
        self.model_.eval()
        with torch.no_grad():
            logits, _ = self.model_(Xt)
            p = F.softmax(logits, dim=1).detach().cpu().numpy()
        p = np.nan_to_num(p, nan=0.5, posinf=1.0, neginf=0.0)
        return p

    def predict(self, X):
        return self.classes_[np.argmax(self.predict_proba(X), axis=1)]

    def get_gene_importance(self):
        check = getattr(self, "gene_importance_", None)
        if check is None:
            raise RuntimeError("Model must be fitted first.")
        return check


# =============================================================================
# CROSS-VALIDATION SETUP  (dataset-aware stratification)
# =============================================================================

print()
print("=" * 80)
print("STARTING NESTED GENE SELECTION")
print("=" * 80)

train_strata = (
    combined_df.iloc[tr]["dataset"].astype(str)
    + "_"
    + combined_df.iloc[tr]["label"].astype(str)
).values

try:
    cv_splits = list(
        StratifiedKFold(n_splits=N_SPLITS, shuffle=True, random_state=SEED).split(
            Xtr, train_strata
        )
    )
    print("\nCV stratification: dataset + diagnosis")
except ValueError:
    print("\nCV stratification: diagnosis only (fallback)")
    cv_splits = list(
        StratifiedKFold(n_splits=N_SPLITS, shuffle=True, random_state=SEED).split(
            Xtr, ytr
        )
    )

fold_gene_importance = []
fold_models = []
fold_auc = []
fold_acc = []
fold_f1 = []
fold_selected_genes = []
cv_val_probs = []
cv_val_labels = []

# =============================================================================
# CV LOOP
# =============================================================================

for fold, (train_idx, valid_idx) in enumerate(cv_splits, start=1):
    print()
    print("=" * 80)
    print(f"CV FOLD {fold}/{N_SPLITS}")
    print("=" * 80)

    X_train_fold = Xtr[train_idx]
    y_train_fold = ytr[train_idx]
    X_valid_fold = Xtr[valid_idx]
    y_valid_fold = ytr[valid_idx]

    print("\nBuilding gene correlation graph from training fold...")
    corr_idx, corr_mat = build_gene_correlation_matrix(
        X_train_fold, max_genes=MAX_CORR_GENES
    )
    print(f"Correlation graph genes: {len(corr_idx):,}")

    clf = SGAPCClassifier(
        epochs=EPOCHS,
        lr=LEARNING_RATE,
        batch_size=BATCH_SIZE,
        temperature=TEMPERATURE,
        sparsity_lambda=SPARSITY_LAMBDA,
        correlation_lambda=CORRELATION_LAMBDA,
        separation_lambda=SEPARATION_LAMBDA,
        weight_decay=WEIGHT_DECAY,
        label_smoothing=LABEL_SMOOTHING,
        noise_std=NOISE_STD,
        random_state=SEED + fold,
        correlation_indices=corr_idx,
        correlation_matrix=corr_mat,
    )

    print("\nTraining SGAPC...")
    clf.fit(X_train_fold, y_train_fold)
    fold_models.append(clf)

    val_prob = clf.predict_proba(X_valid_fold)[:, 1]
    cv_val_probs.append(val_prob)
    cv_val_labels.append(y_valid_fold)

    val_auc = roc_auc_score(y_valid_fold, val_prob)
    val_pred = (val_prob >= 0.5).astype(int)
    val_acc = accuracy_score(y_valid_fold, val_pred)
    val_f1 = f1_score(y_valid_fold, val_pred)

    fold_auc.append(val_auc)
    fold_acc.append(val_acc)
    fold_f1.append(val_f1)

    print()
    print(f"Validation ROC-AUC  : {val_auc:.4f}")
    print(f"Validation Accuracy : {val_acc:.4f}  (threshold = 0.50)")
    print(f"Validation F1       : {val_f1:.4f}  (threshold = 0.50)")

    importance = clf.get_gene_importance()
    fold_gene_importance.append(importance)
    ranking = np.argsort(importance)[::-1]
    fold_selected_genes.append([genes[i] for i in ranking[:N_TOP_GENES]])

    print(f"\nTOP {N_TOP_GENES} GENES - FOLD {fold}")
    print("-" * 80)
    for rank, index in enumerate(ranking[:N_TOP_GENES], start=1):
        print(f"{rank:2d}. {genes[index]:<25} attention={importance[index]:.6f}")

# =============================================================================
# OPTIMAL THRESHOLD FROM POOLED CV PREDICTIONS
# =============================================================================

print()
print("=" * 80)
print("OPTIMAL THRESHOLD SEARCH  (from CV predictions)")
print("=" * 80)

cv_val_probs_pooled = np.concatenate(cv_val_probs)
cv_val_labels_pooled = np.concatenate(cv_val_labels)

thresholds = np.linspace(0.05, 0.95, 181)
best_score = -1.0
best_threshold = 0.5
for t in thresholds:
    pred = (cv_val_probs_pooled >= t).astype(int)
    acc = accuracy_score(cv_val_labels_pooled, pred)
    f1 = f1_score(cv_val_labels_pooled, pred)
    score = 0.5 * acc + 0.5 * f1
    if score > best_score:
        best_score = score
        best_threshold = float(t)

print(f"\nOptimal threshold (0.5*acc + 0.5*f1): {best_threshold:.3f}")

fold_acc_opt = []
fold_f1_opt = []
for fold, (_, valid_idx) in enumerate(cv_splits, start=1):
    pred = (cv_val_probs[fold - 1] >= best_threshold).astype(int)
    fold_acc_opt.append(accuracy_score(ytr[valid_idx], pred))
    fold_f1_opt.append(f1_score(ytr[valid_idx], pred))

# =============================================================================
# CV PERFORMANCE REPORT
# =============================================================================

print()
print("=" * 80)
print("CROSS-VALIDATION PERFORMANCE")
print("=" * 80)

fold_auc = np.asarray(fold_auc)
fold_acc = np.asarray(fold_acc)
fold_f1 = np.asarray(fold_f1)
fold_acc_opt = np.asarray(fold_acc_opt)
fold_f1_opt = np.asarray(fold_f1_opt)

print("\nPer-fold (threshold = 0.50):")
for i in range(N_SPLITS):
    print(
        f"  Fold {i + 1}: "
        f"AUC={fold_auc[i]:.4f} | "
        f"Acc={fold_acc[i]:.4f} | "
        f"F1={fold_f1[i]:.4f}"
    )

print(f"\nPer-fold (threshold = {best_threshold:.3f}):")
for i in range(N_SPLITS):
    print(
        f"  Fold {i + 1}: " f"Acc={fold_acc_opt[i]:.4f} | " f"F1={fold_f1_opt[i]:.4f}"
    )

print("\nSummary (CV):")
print(f"  Mean AUC           : {np.mean(fold_auc):.4f}  (± {np.std(fold_auc):.4f})")
print(f"  Mean Acc @ 0.50    : {np.mean(fold_acc):.4f}  (± {np.std(fold_acc):.4f})")
print(f"  Mean F1  @ 0.50    : {np.mean(fold_f1):.4f}  (± {np.std(fold_f1):.4f})")
print(
    f"  Mean Acc @ optimal : {np.mean(fold_acc_opt):.4f}  (± {np.std(fold_acc_opt):.4f})"
)
print(
    f"  Mean F1  @ optimal : {np.mean(fold_f1_opt):.4f}  (± {np.std(fold_f1_opt):.4f})"
)

# =============================================================================
# CONSENSUS GENE IMPORTANCE
# =============================================================================

print()
print("=" * 80)
print("BUILDING GENE CONSENSUS")
print("=" * 80)

importance_matrix = np.vstack(fold_gene_importance)

mean_importance = np.mean(importance_matrix, axis=0)
std_importance = np.std(importance_matrix, axis=0)
selection_frequency = np.mean(importance_matrix >= GENE_THRESHOLD, axis=0)

top10_frequency = np.zeros(len(genes), dtype=float)
for fold_genes in fold_selected_genes:
    for gene in fold_genes:
        top10_frequency[genes.index(gene)] += 1
top10_frequency /= N_SPLITS

rank_matrix = np.argsort(np.argsort(-importance_matrix, axis=1), axis=1) + 1
mean_rank = np.mean(rank_matrix, axis=0)
rank_score = 1.0 - (mean_rank - 1) / max(len(genes) - 1, 1)

positive_importance = np.maximum(mean_importance, 0)
max_imp = np.max(positive_importance)
importance_score = (
    positive_importance / max_imp if max_imp > 0 else np.zeros_like(positive_importance)
)

consensus_score = (
    0.40 * importance_score
    + 0.30 * rank_score
    + 0.20 * selection_frequency
    + 0.10 * top10_frequency
)

consensus_df = (
    pd.DataFrame(
        {
            "gene": genes,
            "mean_attention": mean_importance,
            "std_attention": std_importance,
            "selection_frequency": selection_frequency,
            "top10_frequency": top10_frequency,
            "mean_rank": mean_rank,
            "rank_score": rank_score,
            "importance_score": importance_score,
            "consensus_score": consensus_score,
        }
    )
    .sort_values(
        ["consensus_score", "selection_frequency", "mean_attention"], ascending=False
    )
    .reset_index(drop=True)
)
consensus_df["consensus_rank"] = np.arange(len(consensus_df)) + 1

top10 = consensus_df.head(N_TOP_GENES).copy()

print()
print("=" * 80)
print("FINAL CONSENSUS TOP-10 GENES")
print("=" * 80)
print()
for _, row in top10.iterrows():
    print(
        f"{int(row['consensus_rank']):2d}. {row['gene']:<25} "
        f"score={row['consensus_score']:.6f} | "
        f"attention={row['mean_attention']:.6f} | "
        f"CV support={row['selection_frequency']:.2%} | "
        f"Top-10={row['top10_frequency']:.2%}"
    )

# =============================================================================
# FINAL MODEL (trained on ALL training data)
# =============================================================================

print()
print("=" * 80)
print("TRAINING FINAL MODEL ON FULL TRAINING DATA")
print("=" * 80)

final_corr_idx, final_corr_mat = build_gene_correlation_matrix(
    Xtr, max_genes=MAX_CORR_GENES
)

final_model = SGAPCClassifier(
    epochs=EPOCHS,
    lr=LEARNING_RATE,
    batch_size=BATCH_SIZE,
    temperature=TEMPERATURE,
    sparsity_lambda=SPARSITY_LAMBDA,
    correlation_lambda=CORRELATION_LAMBDA,
    separation_lambda=SEPARATION_LAMBDA,
    weight_decay=WEIGHT_DECAY,
    label_smoothing=LABEL_SMOOTHING,
    noise_std=NOISE_STD,
    random_state=SEED,
    correlation_indices=final_corr_idx,
    correlation_matrix=final_corr_mat,
)
final_model.fit(Xtr, ytr)

# =============================================================================
# INDEPENDENT TEST EVALUATION
# =============================================================================

print()
print("=" * 80)
print("INDEPENDENT TEST EVALUATION")
print("=" * 80)

# A) Fold-model ensemble
test_prob_ensemble = np.mean([m.predict_proba(Xte)[:, 1] for m in fold_models], axis=0)
test_auc_ens = roc_auc_score(yte, test_prob_ensemble)

test_pred_ens_05 = (test_prob_ensemble >= 0.50).astype(int)
test_pred_ens_opt = (test_prob_ensemble >= best_threshold).astype(int)

test_acc_ens_05 = accuracy_score(yte, test_pred_ens_05)
test_f1_ens_05 = f1_score(yte, test_pred_ens_05)
test_acc_ens_opt = accuracy_score(yte, test_pred_ens_opt)
test_f1_ens_opt = f1_score(yte, test_pred_ens_opt)

# B) Single final model
test_prob_final = final_model.predict_proba(Xte)[:, 1]
test_auc_final = roc_auc_score(yte, test_prob_final)

test_pred_final_05 = (test_prob_final >= 0.50).astype(int)
test_pred_final_opt = (test_prob_final >= best_threshold).astype(int)

test_acc_final_05 = accuracy_score(yte, test_pred_final_05)
test_f1_final_05 = f1_score(yte, test_pred_final_05)
test_acc_final_opt = accuracy_score(yte, test_pred_final_opt)
test_f1_final_opt = f1_score(yte, test_pred_final_opt)

print()
print("A) Fold-model ensemble (recommended):")
print(f"   Test AUC                  : {test_auc_ens:.4f}")
print(f"   Test Acc @ 0.50           : {test_acc_ens_05:.4f}")
print(f"   Test F1  @ 0.50           : {test_f1_ens_05:.4f}")
print(f"   Test Acc @ {best_threshold:.3f}         : {test_acc_ens_opt:.4f}")
print(f"   Test F1  @ {best_threshold:.3f}         : {test_f1_ens_opt:.4f}")

print()
print("B) Single final model:")
print(f"   Test AUC                  : {test_auc_final:.4f}")
print(f"   Test Acc @ 0.50           : {test_acc_final_05:.4f}")
print(f"   Test F1  @ 0.50           : {test_f1_final_05:.4f}")
print(f"   Test Acc @ {best_threshold:.3f}         : {test_acc_final_opt:.4f}")
print(f"   Test F1  @ {best_threshold:.3f}         : {test_f1_final_opt:.4f}")

cm_ens = confusion_matrix(yte, test_pred_ens_opt)
cm_fin = confusion_matrix(yte, test_pred_final_opt)

print("\nEnsemble confusion matrix (optimal threshold):")
print(f"   TN={cm_ens[0,0]}, FP={cm_ens[0,1]}, FN={cm_ens[1,0]}, TP={cm_ens[1,1]}")

print("\nSingle-model confusion matrix (optimal threshold):")
print(f"   TN={cm_fin[0,0]}, FP={cm_fin[0,1]}, FN={cm_fin[1,0]}, TP={cm_fin[1,1]}")

# =============================================================================
# FINAL MODEL LEARNED GENE IMPORTANCE
# =============================================================================

final_importance = final_model.get_gene_importance()
final_ranking = np.argsort(final_importance)[::-1]

print()
print("=" * 80)
print("FINAL MODEL LEARNED TOP-10 GENES")
print("=" * 80)
print()
for rank, index in enumerate(final_ranking[:N_TOP_GENES], start=1):
    print(f"{rank:2d}. {genes[index]:<25} attention={final_importance[index]:.6f}")

# =============================================================================
# SAVE RESULTS
# =============================================================================

consensus_df.to_csv(
    os.path.join(OUTPUT_DIR, "consensus_gene_importance.csv"), index=False
)
top10.to_csv(os.path.join(OUTPUT_DIR, "top10_genes_deep_learning.csv"), index=False)

performance_df = pd.DataFrame(
    {
        "Metric": [
            "Optimal_Threshold",
            "Mean_CV_AUC",
            "Std_CV_AUC",
            "Mean_CV_Accuracy_050",
            "Std_CV_Accuracy_050",
            "Mean_CV_F1_050",
            "Std_CV_F1_050",
            "Mean_CV_Accuracy_opt",
            "Std_CV_Accuracy_opt",
            "Mean_CV_F1_opt",
            "Std_CV_F1_opt",
            "Test_AUC_Ensemble",
            "Test_Accuracy_050_Ensemble",
            "Test_F1_050_Ensemble",
            "Test_Accuracy_opt_Ensemble",
            "Test_F1_opt_Ensemble",
            "Test_AUC_FinalModel",
            "Test_Accuracy_050_FinalModel",
            "Test_F1_050_FinalModel",
            "Test_Accuracy_opt_FinalModel",
            "Test_F1_opt_FinalModel",
        ],
        "Value": [
            best_threshold,
            np.mean(fold_auc),
            np.std(fold_auc),
            np.mean(fold_acc),
            np.std(fold_acc),
            np.mean(fold_f1),
            np.std(fold_f1),
            np.mean(fold_acc_opt),
            np.std(fold_acc_opt),
            np.mean(fold_f1_opt),
            np.std(fold_f1_opt),
            test_auc_ens,
            test_acc_ens_05,
            test_f1_ens_05,
            test_acc_ens_opt,
            test_f1_ens_opt,
            test_auc_final,
            test_acc_final_05,
            test_f1_final_05,
            test_acc_final_opt,
            test_f1_final_opt,
        ],
    }
)
performance_df.to_csv(os.path.join(OUTPUT_DIR, "model_performance.csv"), index=False)

print()
print(f"Results saved to: {OUTPUT_DIR}")

# =============================================================================
# FINAL SUMMARY
# =============================================================================

print()
print("=" * 80)
print("STEP 18 COMPLETE")
print("=" * 80)
print()
print(f"Samples                 : {len(combined_df):,}")
print(f"Genes                   : {len(genes):,}")
print(f"Training samples        : {len(tr):,}")
print(f"Independent test        : {len(te):,}")
print(f"CV folds                : {N_SPLITS}")
print(f"Optimal threshold       : {best_threshold:.3f}")
print()
print(f"Mean CV AUC             : {np.mean(fold_auc):.4f}  (± {np.std(fold_auc):.4f})")
print(f"Mean CV Acc @ 0.50      : {np.mean(fold_acc):.4f}")
print(f"Mean CV F1  @ 0.50      : {np.mean(fold_f1):.4f}")
print(f"Mean CV Acc @ optimal   : {np.mean(fold_acc_opt):.4f}")
print(f"Mean CV F1  @ optimal   : {np.mean(fold_f1_opt):.4f}")
print()
print("Ensemble test:")
print(f"  AUC                   : {test_auc_ens:.4f}")
print(f"  Accuracy @ optimal    : {test_acc_ens_opt:.4f}")
print(f"  F1       @ optimal    : {test_f1_ens_opt:.4f}")
print()
print("Single-model test:")
print(f"  AUC                   : {test_auc_final:.4f}")
print(f"  Accuracy @ optimal    : {test_acc_final_opt:.4f}")
print(f"  F1       @ optimal    : {test_f1_final_opt:.4f}")
print()
print(f"Final genes             : {N_TOP_GENES}")
print()
print("CONSENSUS TOP-10")
print("-" * 80)
for _, row in top10.iterrows():
    print(f"{int(row['consensus_rank']):2d}. {row['gene']}")
print()
print(f"Results saved to: {OUTPUT_DIR}")
print()
print("=" * 80)

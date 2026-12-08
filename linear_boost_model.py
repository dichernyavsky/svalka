"""Weighted L2 boosting with numeric splits and affine ridge leaves.

Pass the training arguments of fit_boosted from the original example. This
implementation supports the raw target, the MSE criterion and positive ridge
alpha. Thresholds and leaf models use float64 inputs. The split search runs
without joblib workers.
"""

from dataclasses import dataclass
from numbers import Integral

import numpy as np


@dataclass(frozen=True)
class AffineModel:
    coef_: np.ndarray
    intercept_: float

    def predict(self, X):
        return X @ self.coef_ + self.intercept_


@dataclass(frozen=True)
class Leaf:
    threshold: tuple[tuple[int, str, float], ...]
    model: AffineModel
    n_samples: int


@dataclass
class LinearTree:
    n_features_in_: int
    _linear_features: np.ndarray
    _splits: dict[str, tuple[int, float]]
    _leaves: dict[str, Leaf]

    def _predict(self, X, X_linear):
        out = np.empty(len(X), dtype=np.float64)
        pending = [("", np.arange(len(X)))]
        while pending:
            path, rows = pending.pop()
            if not len(rows):
                continue
            if path in self._leaves:
                out[rows] = self._leaves[path].model.predict(X_linear[rows])
                continue

            feature, cutoff = self._splits[path]
            left = X[rows, feature] <= cutoff
            pending.append((path + "R", rows[~left]))
            pending.append((path + "L", rows[left]))
        return out

    def predict(self, X):
        X = _feature_matrix(X, self.n_features_in_)
        return self._predict(X, X[:, self._linear_features])


@dataclass
class BoostedLinearTrees:
    base: float
    learning_rate: float
    trees: list[LinearTree]
    alphas: list[float]

    def predict(self, X, n_stages=None):
        if n_stages is None:
            n_stages = len(self.trees)
        if not isinstance(n_stages, Integral) or not 0 <= n_stages <= len(self.trees):
            raise ValueError("n_stages must be between zero and the number of trees.")
        width = self.trees[0].n_features_in_ if self.trees else None
        X = _feature_matrix(X, width)
        out = np.full(len(X), self.base, dtype=np.float64)
        if n_stages:
            X_linear = X[:, self.trees[0]._linear_features]
            for tree, alpha in zip(self.trees[:n_stages], self.alphas[:n_stages]):
                out += (self.learning_rate * alpha) * tree._predict(X, X_linear)
        return out

    @property
    def total_pieces(self):
        return sum(len(tree._leaves) for tree in self.trees)


@dataclass(frozen=True)
class _BinnedFeature:
    index: int
    cutoffs: np.ndarray
    ids: np.ndarray


def _feature_matrix(X, expected_width=None):
    X = np.asarray(X, dtype=np.float64)
    if X.ndim != 2 or not np.isfinite(X).all():
        raise ValueError("X must be a finite, two-dimensional numeric matrix.")
    if expected_width is not None and X.shape[1] != expected_width:
        raise ValueError(f"Expected {expected_width} features, got {X.shape[1]}.")
    return X


def _feature_indices(indices, width):
    if indices is None:
        return np.arange(width)
    indices = np.asarray(indices)
    if indices.ndim != 1 or (indices.size and indices.dtype.kind not in "iu"):
        raise ValueError("Feature indices must be a sequence of integers.")
    if (indices < 0).any() or (indices >= width).any():
        raise ValueError("A feature index is outside X.")
    return np.unique(indices).astype(np.intp, copy=False)


def _bin_features(X, split_indices, max_bins, sample=None):
    fractions = np.linspace(0.0, 1.0, max_bins)[1:-1]
    features = []
    for index in split_indices:
        values = X[:, index] if sample is None else X[sample, index]
        if values.min() == values.max():
            continue
        cutoffs = np.unique(np.quantile(values, fractions))
        ids = np.searchsorted(cutoffs, values, side="left")
        ids = ids.astype(np.min_scalar_type(len(cutoffs)), copy=False)
        features.append(_BinnedFeature(int(index), cutoffs, ids))
    return features


def _fit_affine(design, x_offset, r_offset, alpha):
    X_weighted = design[:, :-1]
    r_weighted = design[:, -1]
    rhs = X_weighted.T @ r_weighted
    system = X_weighted.T @ X_weighted
    diagonal = np.arange(1, len(rhs))
    system[diagonal, diagonal] += alpha
    coefficients = np.linalg.solve(system, rhs)
    error = r_weighted - X_weighted @ coefficients
    intercept = coefficients[0] + r_offset - x_offset @ coefficients[1:]
    return AffineModel(coefficients[1:], float(intercept)), float(error @ error / system[0, 0])


def _grow_tree(X_linear, residual, weights, binned_features, linear_indices, width, args,
               training_prediction=None):
    x_offset = X_linear.mean(axis=0)
    r_offset = residual.mean()
    design = weighted_design(X_linear, residual, weights, offsets=(x_offset, r_offset))
    min_leaf = args.min_samples_leaf
    if not isinstance(min_leaf, Integral):
        min_leaf = max(3, int(np.ceil(min_leaf * len(residual))))
    min_split = max(6, 2 * min_leaf)

    tree = LinearTree(width, linear_indices, {}, {})
    pending = [("", (), np.arange(len(residual)))]
    while pending:
        path, conditions, rows = pending.pop()
        node_design = design[rows] if path else design
        model, loss = _fit_affine(node_design, x_offset, r_offset, args.alpha)
        best_feature = None
        if len(path) < args.depth and len(rows) >= min_split:
            best_loss = loss if path else round(loss, 5)
            for feature in binned_features:
                ids = feature.ids[rows] if path else feature.ids
                losses = split_losses(node_design, ids, len(feature.cutoffs) + 1,
                                      alpha=args.alpha, min_samples_leaf=min_leaf)
                rounded = np.round(losses, 5)
                cut = int(rounded.argmin())
                if rounded[cut] < best_loss:
                    best_feature, best_cut, best_loss = feature, cut, rounded[cut]

        if best_feature is None:
            tree._leaves[path] = Leaf(conditions, model, len(rows))
            if training_prediction is not None:
                training_prediction[rows] = model.predict(X_linear[rows])
            continue

        feature_index = best_feature.index
        cutoff = float(best_feature.cutoffs[best_cut])
        tree._splits[path] = (feature_index, cutoff)
        left = best_feature.ids[rows] <= best_cut
        pending.append((path + "R", conditions + ((feature_index, "R", cutoff),), rows[~left]))
        pending.append((path + "L", conditions + ((feature_index, "L", cutoff),), rows[left]))

    return tree


def line_search_scale(residual, direction, weights):
    weighted_direction = direction if weights is None else weights * direction
    denominator = float(direction @ weighted_direction)
    return float(residual @ weighted_direction) / denominator if denominator > 0 else 1.0


def fit_boosted(X, y, weights, split_idx, linear_idx, args):
    """Fit on raw-target residuals using the visible original fit_boosted API.

    Each leaf stores (feature, 'L' or 'R', full-precision threshold) path
    conditions, coefficients in tree._linear_features order, and an intercept.
    Multiply a tree's output by ensemble.learning_rate * ensemble.alphas[m].
    """
    if getattr(args, "target_transform", "raw") != "raw" or args.criterion != "mse":
        raise ValueError("Only the raw target and the MSE criterion are supported.")
    if not np.isfinite(args.alpha) or args.alpha <= 0:
        raise ValueError("Expected positive, finite ridge alpha.")
    if not 0 < args.subsample <= 1 or not np.isfinite(args.learning_rate) or args.learning_rate <= 0:
        raise ValueError("Expected subsample in (0, 1] and a finite positive learning rate.")
    if (not isinstance(args.n_stages, Integral) or args.n_stages < 0
            or not isinstance(args.depth, Integral) or args.depth < 0
            or not isinstance(args.max_bins, Integral) or args.max_bins < 3):
        raise ValueError("Expected nonnegative integer n_stages and depth, and max_bins >= 3.")
    min_leaf = args.min_samples_leaf
    if not (min_leaf >= 1 if isinstance(min_leaf, Integral) else 0 < min_leaf < 1):
        raise ValueError("Expected a positive integer or a fraction in (0, 1) for min_samples_leaf.")

    X = _feature_matrix(X)
    y = np.asarray(y, dtype=np.float64)
    n, width = X.shape
    if n == 0 or y.shape != (n,) or not np.isfinite(y).all():
        raise ValueError("Expected a nonempty target vector with one finite value per row.")
    base = float(y.mean())
    if weights is not None:
        weights = np.asarray(weights, dtype=np.float64)
        if (weights.shape != y.shape or not np.isfinite(weights).all()
                or (weights < 0).any() or not (weights > 0).any()):
            raise ValueError("Expected finite nonnegative weights with positive total.")
        base = float(np.average(y, weights=weights))

    split_indices = _feature_indices(split_idx, width)
    linear_indices = _feature_indices(linear_idx, width)
    X_linear = X[:, linear_indices]
    rng = np.random.default_rng([args.seed, 0])
    fitted = np.full(n, base, dtype=np.float64)
    ensemble = BoostedLinearTrees(base, args.learning_rate, [], [])
    sample_size = int(round(args.subsample * n))
    if sample_size == 0 and args.n_stages:
        raise ValueError("The subsample must contain at least one row.")
    if args.subsample == 1:
        full_bins = _bin_features(X, split_indices, args.max_bins) if args.depth and args.n_stages else ()
        direction = np.empty(n, dtype=np.float64)

    for _ in range(args.n_stages):
        residual = y - fitted
        if args.subsample == 1:
            tree = _grow_tree(X_linear, residual, weights, full_bins, linear_indices,
                              width, args, training_prediction=direction)
        else:
            rows = rng.choice(n, size=sample_size, replace=False)
            sample_weights = None if weights is None else weights[rows]
            bins = _bin_features(X, split_indices, args.max_bins, rows) if args.depth else ()
            tree = _grow_tree(X_linear[rows], residual[rows], sample_weights, bins,
                              linear_indices, width, args)
            direction = tree._predict(X, X_linear)

        alpha = line_search_scale(residual, direction, weights) if args.line_search else 1.0
        fitted += (args.learning_rate * alpha) * direction
        ensemble.trees.append(tree)
        ensemble.alphas.append(alpha)
    return ensemble


def weighted_design(X_linear, residual, sample_weight=None, *, offsets=None):
    """Build sqrt(W) * [1, X_linear, residual] once for the tree or node."""
    X_linear = np.asarray(X_linear, dtype=np.float64)
    residual = np.asarray(residual, dtype=np.float64)
    if X_linear.ndim != 2 or residual.shape != (len(X_linear),) or not len(residual):
        raise ValueError("Expected a nonempty feature matrix and one residual per row.")
    if not np.isfinite(X_linear).all() or not np.isfinite(residual).all():
        raise ValueError("Features and residuals must be finite.")

    design = np.empty((len(residual), X_linear.shape[1] + 2), dtype=np.float64)
    design[:, 0] = 1.0
    # Shifting features and target leaves both slopes and errors unchanged.
    if offsets is None:
        offsets = (X_linear.mean(axis=0), residual.mean())
    x_offset, r_offset = offsets
    design[:, 1:-1] = X_linear - x_offset
    design[:, -1] = residual - r_offset
    if sample_weight is not None:
        weights = np.asarray(sample_weight, dtype=np.float64)
        if (weights.shape != residual.shape or not np.isfinite(weights).all()
                or (weights < 0).any() or not (weights > 0).any()):
            raise ValueError("Expected finite nonnegative weights with positive total.")
        design *= np.sqrt(weights)[:, None]
    return design


def _ridge_sse(grams, alpha):
    rhs = grams[:, :-1, -1]
    systems = grams[:, :-1, :-1].copy()
    slope_diagonal = np.arange(1, rhs.shape[1])
    systems[:, slope_diagonal, slope_diagonal] += alpha
    coefficients = np.linalg.solve(systems, rhs[:, :, None])[:, :, 0]

    # The fit uses the ridge penalty. The split criterion uses only data error.
    sse = grams[:, -1, -1] - np.einsum("bi,bi->b", coefficients, rhs)
    sse -= alpha * np.square(coefficients[:, 1:]).sum(axis=1)
    return np.maximum(sse, 0.0)


def split_losses(design, bin_ids, n_bins, *, alpha, min_samples_leaf):
    """Return weighted MSE for each of n_bins - 1 cut positions.

    Build bin_ids with np.searchsorted(sorted_thresholds, x, side="left").
    Position b sends bins <= b left, matching x <= sorted_thresholds[b].
    Pass the same columns and rows to weighted_design as the leaf fit uses.
    Infeasible cuts have infinite loss. The ridge convention is weighted SSE
    plus alpha * ||slopes||² with an unpenalized intercept and alpha > 0.
    """
    if not np.isfinite(alpha) or alpha <= 0 or min_samples_leaf < 1 or n_bins < 1:
        raise ValueError("Expected positive alpha, min_samples_leaf and n_bins.")
    bin_ids = np.asarray(bin_ids)
    if (bin_ids.shape != (len(design),) or bin_ids.dtype.kind not in "iu"
            or (bin_ids < 0).any() or (bin_ids >= n_bins).any()):
        raise ValueError("Expected one integer bin ID in [0, n_bins) per row.")

    counts = np.bincount(bin_ids.astype(np.intp, copy=False), minlength=n_bins)
    stops = counts.cumsum()
    losses = np.full(n_bins - 1, np.inf)
    enough_left = stops[:-1] >= min_samples_leaf
    enough_right = len(design) - stops[:-1] >= min_samples_leaf
    eligible = enough_left & enough_right
    if not eligible.any():
        return losses

    grouped = design[np.argsort(bin_ids, kind="stable")]
    grams = np.zeros((n_bins, design.shape[1], design.shape[1]), dtype=np.float64)
    for b in np.flatnonzero(counts):
        block = grouped[stops[b] - counts[b]:stops[b]]
        grams[b] = block.T @ block

    left = np.cumsum(grams[:-1], axis=0)
    right = np.cumsum(grams[:0:-1], axis=0)[::-1]
    eligible &= (left[:, 0, 0] > 0) & (right[:, 0, 0] > 0)
    left, right = left[eligible], right[eligible]
    if len(left):
        total_weight = left[:, 0, 0] + right[:, 0, 0]
        losses[eligible] = (_ridge_sse(left, alpha) + _ridge_sse(right, alpha)) / total_weight
    return losses

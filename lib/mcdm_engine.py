
"""URBLYS Multi-Criteria Decision-Making Engine."""

import numpy as np
import pandas as pd


class MCDMEngine:

    @staticmethod
    def topsis(decision_matrix, weights, directions, alternative_names=None):
        """
        TOPSIS ranking.

        Rows: alternatives
        Columns: criteria
        directions: 'benefit' or 'cost'
        """

        matrix = np.asarray(decision_matrix, dtype=float)
        weights = np.asarray(weights, dtype=float)

        if matrix.ndim != 2:
            raise ValueError("Decision matrix must be 2-dimensional.")

        n_alternatives, n_criteria = matrix.shape

        if n_alternatives < 2:
            raise ValueError("At least two alternatives are required.")

        if n_criteria < 1:
            raise ValueError("At least one criterion is required.")

        if weights.ndim != 1 or len(weights) != n_criteria:
            raise ValueError("Weights must match the number of criteria.")

        if len(directions) != n_criteria:
            raise ValueError("Directions must match the number of criteria.")

        if not np.all(np.isfinite(matrix)):
            raise ValueError("Decision matrix contains missing or infinite values.")

        if not np.all(np.isfinite(weights)) or np.any(weights <= 0):
            raise ValueError("Weights must be finite and strictly positive.")

        if not np.isclose(weights.sum(), 1.0, atol=1e-8):
            raise ValueError("Weights must sum to 1.")

        directions = [d.lower() for d in directions]

        if not all(d in ("benefit", "cost") for d in directions):
            raise ValueError("Each direction must be 'benefit' or 'cost'.")

        if alternative_names is None:
            alternative_names = [
                f"Alternative_{i+1}" for i in range(n_alternatives)
            ]

        if len(alternative_names) != n_alternatives:
            raise ValueError("Alternative names must match the matrix rows.")

        # Vector normalization
        norms = np.sqrt(np.sum(matrix ** 2, axis=0))

        if np.any(norms == 0):
            raise ValueError("A criterion column cannot contain only zeros.")

        normalized = matrix / norms

        # Weighted normalized matrix
        weighted = normalized * weights

        # Ideal best and worst
        ideal_best = np.empty(n_criteria)
        ideal_worst = np.empty(n_criteria)

        for j, direction in enumerate(directions):
            if direction == "benefit":
                ideal_best[j] = weighted[:, j].max()
                ideal_worst[j] = weighted[:, j].min()
            else:
                ideal_best[j] = weighted[:, j].min()
                ideal_worst[j] = weighted[:, j].max()

        # Euclidean distances
        distance_best = np.sqrt(
            np.sum((weighted - ideal_best) ** 2, axis=1)
        )

        distance_worst = np.sqrt(
            np.sum((weighted - ideal_worst) ** 2, axis=1)
        )

        denominator = distance_best + distance_worst

        scores = np.divide(
            distance_worst,
            denominator,
            out=np.full_like(distance_worst, 0.5),
            where=denominator > 0
        )

        results = pd.DataFrame({
            "Alternative": alternative_names,
            "TOPSIS_Score": scores,
            "Distance_to_Ideal_Best": distance_best,
            "Distance_to_Ideal_Worst": distance_worst
        })

        results["Rank"] = (
            results["TOPSIS_Score"]
            .rank(method="min", ascending=False)
            .astype(int)
        )

        return results.sort_values(
            "Rank"
        ).reset_index(drop=True)

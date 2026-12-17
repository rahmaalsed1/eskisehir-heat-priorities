import numpy as np


class WeightingEngine:

    @staticmethod
    def equal_weights(criteria):
        if not criteria:
            raise ValueError("Criteria list cannot be empty.")

        weight = 1.0 / len(criteria)
        return {criterion: weight for criterion in criteria}

    @staticmethod
    def ahp_weights(pairwise_matrix):
        matrix = np.asarray(pairwise_matrix, dtype=float)

        if matrix.ndim != 2 or matrix.shape[0] != matrix.shape[1]:
            raise ValueError("AHP matrix must be square.")

        n = matrix.shape[0]

        if n == 0 or np.any(matrix <= 0):
            raise ValueError("AHP values must be positive.")

        if not np.allclose(matrix, 1 / matrix.T):
            raise ValueError("AHP matrix must be reciprocal.")

        if not np.allclose(np.diag(matrix), 1.0):
            raise ValueError("AHP diagonal values must equal 1.")

        eigenvalues, eigenvectors = np.linalg.eig(matrix)
        index = np.argmax(eigenvalues.real)
        max_eigenvalue = eigenvalues[index].real

        weights = np.abs(eigenvectors[:, index].real)
        weights /= weights.sum()

        if n <= 2:
            consistency_ratio = 0.0
        else:
            random_index = {
                3: 0.58, 4: 0.90, 5: 1.12,
                6: 1.24, 7: 1.32, 8: 1.41,
                9: 1.45, 10: 1.49
            }

            if n not in random_index:
                raise ValueError("AHP supports matrix sizes 1 to 10.")

            consistency_index = (
                max_eigenvalue - n
            ) / (n - 1)

            consistency_ratio = (
                consistency_index / random_index[n]
            )

        return {
            "weights": weights,
            "consistency_ratio": float(consistency_ratio),
            "consistent": consistency_ratio <= 0.10
        }

    @staticmethod
    def entropy_weights(decision_matrix):
        matrix = np.asarray(decision_matrix, dtype=float)

        if matrix.ndim != 2:
            raise ValueError("Decision matrix must be 2D.")

        if matrix.shape[0] < 2 or matrix.shape[1] < 1:
            raise ValueError("At least two alternatives are required.")

        if not np.all(np.isfinite(matrix)) or np.any(matrix < 0):
            raise ValueError("Values must be finite and non-negative.")

        column_sums = matrix.sum(axis=0)

        if np.any(column_sums == 0):
            raise ValueError("Every criterion needs a positive column sum.")

        proportions = matrix / column_sums
        k = 1.0 / np.log(matrix.shape[0])

        safe = np.where(proportions > 0, proportions, 1.0)

        entropy = -k * np.sum(
            proportions * np.log(safe), axis=0
        )

        divergence = 1.0 - entropy

        if np.allclose(divergence.sum(), 0):
            weights = np.full(
                matrix.shape[1], 1.0 / matrix.shape[1]
            )
        else:
            weights = divergence / divergence.sum()

        return {
            "weights": weights,
            "entropy": entropy,
            "divergence": divergence
        }

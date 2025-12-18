import torch
device = torch.device("cuda" if torch.cuda.is_available() else "cpu")

def sum_of_diags_torch(matrix: torch.Tensor):
    """Calculates the sum of diagonals in a square matrix.
    equivalent sum_of_diag, but support Pytorch.

    Args:
        matrix (torch.Tensor): Square matrix for which diagonals need to be summed.

    Returns:
        torch.Tensor: A list containing the sums of all diagonals in the matrix, from left to right.

    Raises:
        None

    Examples:
        >>> matrix = torch.tensor([[1, 2, 3],
                                    [4, 5, 6],
                                    [7, 8, 9]])
        >>> sum_of_diag(matrix)
            torch.tensor([7, 12, 15, 8, 3])
    """
    diag_sum = []
    diag_index = torch.linspace(
        -matrix.shape[0] + 1, matrix.shape[0] - 1, 2 * matrix.shape[0] - 1, dtype=int
    )
    for idx in diag_index:
        diag_sum.append(torch.sum(torch.diagonal(matrix, idx)))
    return torch.stack(diag_sum, dim=0)

def find_roots_torch(coefficients: torch.Tensor):
    """Finds the roots of a polynomial defined by its coefficients.
    equivalent to src.utils.find_roots, but support Pytorch.

    Args:
        coefficients (torch.Tensor): List of polynomial coefficients in descending order of powers.

    Returns:
        torch.Tensor: An array containing the roots of the polynomial.

    Raises:
        None

    Examples:
        >>> coefficients = torch.tensor([1, -5, 6])  # x^2 - 5x + 6
        >>> find_roots(coefficients)
        tensor([3., 2.])

    """
    A = torch.diag(torch.ones(len(coefficients) - 2, dtype=coefficients.dtype,device=device), -1)
    A[0, :] = -coefficients[1:] / coefficients[0]
    roots = torch.linalg.eigvals(A)
    return roots

def sum_of_diags_batch_torch(matrix_batch: torch.Tensor) -> torch.Tensor:
    """Calculates the sum of diagonals for each matrix in a batch, vectorized over the batch dimension.

    Args:
        matrix_batch (torch.Tensor): A batch of square matrices of shape (batch_size, n, n).

    Returns:
        torch.Tensor: A tensor containing the sums of diagonals for each matrix in the batch, 
                      with shape (batch_size, 2*n-1).
    """
    n= matrix_batch.shape[1]

    # Create tensor of diagonal indices from -(n-1) to (n-1)
    diag_indices = torch.arange(-n + 1, n, device=matrix_batch.device)

    # Use torch.diagonal to extract diagonals for all matrices in the batch
    diag_sums = torch.stack([torch.diagonal(matrix_batch, offset=idx, dim1=-2, dim2=-1).sum(dim=-1) for idx in diag_indices], dim=-1)

    return diag_sums


def find_roots_batch_torch(coefficients: torch.Tensor, M:int) -> torch.Tensor:
    """Finds the roots of a polynomial defined by its coefficients in batch mode.

    Args:
        coefficients (torch.Tensor): A tensor of shape (batch_size, n) containing the polynomial coefficients
                                     in descending order of powers.

    Returns:
        torch.Tensor: A tensor of shape (batch_size, m) where m is the maximum number of roots found across all polynomials.

    Raises:
        None

    Examples:
        >>> coefficients = torch.tensor([[1, -5, 6],   # x^2 - 5x + 6
        ...                               [1, -3, 2]]) # x^2 - 3x + 2
        >>> find_roots_torch(coefficients)
        tensor([[3., 2.],
                [2., 1.]])
    """
    batch_size, n = coefficients.shape

    # Create companion matrix for the batch
    A = torch.zeros((batch_size, n - 1, n - 1), dtype=coefficients.dtype, device=coefficients.device)

    # Fill the sub-diagonal with 1s
    # Use torch.eye and unsqueeze to match the batch dimension
    A[:, 1:, 0:(n - 2)] = torch.eye(n - 2, device=coefficients.device).unsqueeze(0)

    # Fill the first row based on coefficients
    A[:, 0, :] = -coefficients[:, 1:] / coefficients[:, 0].unsqueeze(1)

    # Calculate eigenvalues (roots) for all companion matrices
    roots = torch.linalg.eigvals(A)

    return roots

def process_roots_batch_torch(roots: torch.Tensor, M:int):

    dist = 0.5
    f = 1

    # Compute the absolute values of the roots (magnitudes)
    abs_roots = torch.abs(roots)

    # Create a mask for roots inside the unit circle (abs(root) < 1)
    inside_unit_circle_mask = abs_roots < 1

    # Filter the roots that are inside the unit circle
    roots_inside_circle = roots * inside_unit_circle_mask

    # Compute the distance of each filtered root from the unit circle
    distance_from_unit_circle = torch.abs(torch.abs(roots_inside_circle) - 1)

    # Sort the roots inside the unit circle by their distance to the unit circle
    sorted_indices = torch.argsort(distance_from_unit_circle, dim=1)

    # Gather the sorted roots
    sorted_roots = torch.gather(roots_inside_circle, 1, sorted_indices)

    # Select the top M roots for each batch
    roots_sorted = sorted_roots[:, :M]

    #Convert to DoA
    roots_angles = torch.angle(roots_sorted)
    doa_pred = torch.arcsin((1 / (2 * torch.pi * dist * f)) * roots_angles)

    return doa_pred

from Bio.Align import PairwiseAligner

# Create aligner
aligner = PairwiseAligner()

# Scoring values
aligner.match_score = 1
aligner.mismatch_score = -1
aligner.open_gap_score = -1
aligner.extend_gap_score = -1


# Function to create and display matrix
def show_matrix(seq1, seq2, mode):

    rows = len(seq1) + 1
    cols = len(seq2) + 1

    # Create an empty matrix
    matrix = [[0 for j in range(cols)] for i in range(rows)]

    # Fill the matrix
    for i in range(1, rows):
        for j in range(1, cols):

            # Match or mismatch
            if seq1[i - 1] == seq2[j - 1]:
                diagonal = matrix[i - 1][j - 1] + 1
            else:
                diagonal = matrix[i - 1][j - 1] - 1

            # Gap in sequence
            up = matrix[i - 1][j] - 1
            left = matrix[i][j - 1] - 1

            if mode == "local":
                matrix[i][j] = max(0, diagonal, up, left)
            else:
                matrix[i][j] = max(diagonal, up, left)

    # Display matrix
    print("\n===== SCORING MATRIX =====")

    print("      -", end=" ")
    for base in seq2:
        print(f"{base:4}", end="")
    print()

    for i in range(rows):
        if i == 0:
            print("-", end=" ")
        else:
            print(seq1[i - 1], end=" ")

        for j in range(cols):
            print(f"{matrix[i][j]:4}", end="")
        print()


print("===== SEQUENCE ALIGNMENT =====")
print("1. Global Alignment (Needleman-Wunsch)")
print("2. Local Alignment (Smith-Waterman)")

choice = input("Choose method (1 or 2): ").strip()

if choice not in ("1", "2"):
    print("Invalid choice! Please select 1 or 2.")

else:
    # Take sequences from user
    seq1 = input("Enter first DNA sequence: ").strip().upper()
    seq2 = input("Enter second DNA sequence: ").strip().upper()

    # Validate sequences
    if not seq1 or not seq2:
        print("Error: Please enter both sequences.")

    elif any(base not in "ATGC" for base in seq1 + seq2):
        print("Error: Use only A, T, G, and C.")

    else:
        # Select alignment method
        if choice == "1":
            aligner.mode = "global"
            method = "Global Alignment (Needleman-Wunsch)"
            mode = "global"
        else:
            aligner.mode = "local"
            method = "Local Alignment (Smith-Waterman)"
            mode = "local"

        # Display matrix
        show_matrix(seq1, seq2, mode)

        # Perform alignment
        alignments = aligner.align(seq1, seq2)

        # Display results
        print("\n===== ALIGNMENT RESULTS =====")
        print("Method:", method)

        if len(alignments) == 0:
            print("No alignment found.")
        else:
            best_alignment = alignments[0]
            print(best_alignment)
            print("Alignment Score:", best_alignment.score)

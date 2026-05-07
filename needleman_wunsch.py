#!/usr/bin/env python3
"""
Q3 - Global Alignment: Needleman-Wunsch Algorithm
Computes the global alignment score of two biological sequences.
"""

def needleman_wunsch(seq1, seq2, match=1, mismatch=-1, gap=-2):
    """
    Classic Needleman-Wunsch DP global alignment.
    Returns (score, aligned_seq1, aligned_seq2).
    """
    m, n = len(seq1), len(seq2)

    # Build DP table
    dp = [[0] * (n + 1) for _ in range(m + 1)]
    for i in range(m + 1):
        dp[i][0] = i * gap
    for j in range(n + 1):
        dp[0][j] = j * gap

    for i in range(1, m + 1):
        for j in range(1, n + 1):
            diag = dp[i-1][j-1] + (match if seq1[i-1] == seq2[j-1] else mismatch)
            up   = dp[i-1][j] + gap
            left = dp[i][j-1] + gap
            dp[i][j] = max(diag, up, left)

    # Traceback
    aligned1, aligned2 = [], []
    i, j = m, n
    while i > 0 or j > 0:
        if i > 0 and j > 0:
            diag = dp[i-1][j-1] + (match if seq1[i-1] == seq2[j-1] else mismatch)
            if dp[i][j] == diag:
                aligned1.append(seq1[i-1])
                aligned2.append(seq2[j-1])
                i -= 1; j -= 1
                continue
        if i > 0 and dp[i][j] == dp[i-1][j] + gap:
            aligned1.append(seq1[i-1])
            aligned2.append('-')
            i -= 1
        else:
            aligned1.append('-')
            aligned2.append(seq2[j-1])
            j -= 1

    a1 = ''.join(reversed(aligned1))
    a2 = ''.join(reversed(aligned2))
    return dp[m][n], a1, a2

def build_match_line(a1, a2):
    return ''.join('|' if c1 == c2 else ' ' for c1, c2 in zip(a1, a2))

def main():
    print("=" * 52)
    print("   Global Alignment — Needleman-Wunsch")
    print("=" * 52)
    print()
    print("Scoring: match=+1  mismatch=-1  gap=-2")
    print()

    seq1 = input("Enter first  sequence: ").strip().upper()
    seq2 = input("Enter second sequence: ").strip().upper()

    if not seq1 or not seq2:
        print("Error: Both sequences must be non-empty.")
        return

    score, a1, a2 = needleman_wunsch(seq1, seq2)
    match_line = build_match_line(a1, a2)

    matches    = match_line.count('|')
    mismatches = sum(1 for c1, c2 in zip(a1, a2) if c1 != '-' and c2 != '-' and c1 != c2)
    gaps       = a1.count('-') + a2.count('-')

    print()
    print("-" * 52)
    print(f"  Alignment:")
    print(f"  Seq1 : {a1}")
    print(f"         {match_line}")
    print(f"  Seq2 : {a2}")
    print("-" * 52)
    print(f"  Global alignment score : {score}")
    print(f"  Matches                : {matches}")
    print(f"  Mismatches             : {mismatches}")
    print(f"  Gaps                   : {gaps}")
    print("-" * 52)
    print()

if __name__ == "__main__":
    main()
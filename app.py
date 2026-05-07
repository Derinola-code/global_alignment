import streamlit as st

def needleman_wunsch(seq1, seq2, match=1, mismatch=-1, gap=-2):
    m, n = len(seq1), len(seq2)

    dp = [[0] * (n + 1) for _ in range(m + 1)]
    for i in range(m + 1): dp[i][0] = i * gap
    for j in range(n + 1): dp[0][j] = j * gap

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
                aligned1.append(seq1[i-1]); aligned2.append(seq2[j-1])
                i -= 1; j -= 1; continue
        if i > 0 and dp[i][j] == dp[i-1][j] + gap:
            aligned1.append(seq1[i-1]); aligned2.append('-'); i -= 1
        else:
            aligned1.append('-'); aligned2.append(seq2[j-1]); j -= 1

    a1 = ''.join(reversed(aligned1))
    a2 = ''.join(reversed(aligned2))
    return dp[m][n], a1, a2


st.title("🔗 Global Alignment — Needleman-Wunsch")
st.markdown("Computes the **global alignment score** of two biological sequences.")
st.divider()

col1, col2 = st.columns(2)
with col1:
    seq1 = st.text_input("Sequence 1", placeholder="e.g. AGCTAGCT").strip().upper()
    seq2 = st.text_input("Sequence 2", placeholder="e.g. AACTAGTT").strip().upper()

with col2:
    match_score    = st.number_input("Match score",    value=1,  step=1)
    mismatch_score = st.number_input("Mismatch score", value=-1, step=1)
    gap_score      = st.number_input("Gap penalty",    value=-2, step=1)

if st.button("Align", type="primary"):
    if not seq1 or not seq2:
        st.error("Please enter both sequences.")
    else:
        score, a1, a2 = needleman_wunsch(
            seq1, seq2,
            match=match_score,
            mismatch=mismatch_score,
            gap=gap_score
        )
        match_line = ''.join('|' if c1 == c2 else ' ' for c1, c2 in zip(a1, a2))
        matches    = match_line.count('|')
        mismatches = sum(1 for c1, c2 in zip(a1, a2) if c1 != '-' and c2 != '-' and c1 != c2)
        gaps       = a1.count('-') + a2.count('-')

        st.divider()
        st.subheader("Results")

        c1, c2, c3, c4 = st.columns(4)
        c1.metric("Alignment score", score)
        c2.metric("Matches",         matches)
        c3.metric("Mismatches",      mismatches)
        c4.metric("Gaps",            gaps)

        st.subheader("Alignment")
        st.code(
            f"Seq1:  {a1}\n"
            f"       {match_line}\n"
            f"Seq2:  {a2}",
            language=None
        )
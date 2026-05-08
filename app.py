import streamlit as st
import pandas as pd
import numpy as np

# PAGE CONFIG
st.set_page_config(
    page_title="Sequence Alignment Lab",
    page_icon="🧬",
    layout="wide"
)

# CUSTOM STYLE
st.markdown("""
<style>

.main {
    background: linear-gradient(
        135deg,
        #020617,
        #0f172a,
        #111827
    );
    color: white;
}

.title {
    text-align: center;
    font-size: 55px;
    font-weight: bold;
    color: #38bdf8;
}

.subtitle {
    text-align: center;
    color: #cbd5e1;
    margin-bottom: 40px;
}

.stTextInput input {
    background-color: #0f172a;
    color: #4ade80;
    border-radius: 12px;
    border: 1px solid #334155;
}

.stButton button {
    width: 100%;
    height: 60px;
    border-radius: 15px;
    border: none;
    font-size: 20px;
    font-weight: bold;
    color: white;
    background: linear-gradient(
        90deg,
        #06b6d4,
        #22c55e
    );
}

.result-box {
    background: rgba(255,255,255,0.05);
    padding: 25px;
    border-radius: 20px;
    margin-top: 25px;
}

.alignment {
    font-size: 22px;
    color: #4ade80;
    font-family: monospace;
    line-height: 2;
}

.metric {
    text-align: center;
    padding: 20px;
    border-radius: 15px;
    background: rgba(255,255,255,0.05);
}

.metric-number {
    font-size: 40px;
    font-weight: bold;
    color: #38bdf8;
}

.metric-label {
    color: #cbd5e1;
}

</style>
""", unsafe_allow_html=True)

# TITLE
st.markdown(
    '<div class="title">🧬 Sequence Alignment Lab</div>',
    unsafe_allow_html=True
)

st.markdown(
    '''
    <div class="subtitle">
    Perform Global and Local Sequence Alignment
    using Needleman-Wunsch and Smith-Waterman Algorithms
    </div>
    ''',
    unsafe_allow_html=True
)

# INPUTS
col1, col2 = st.columns(2)

with col1:
    seq1 = st.text_input(
        "Enter First Sequence",
        value="GATTACA"
    )

with col2:
    seq2 = st.text_input(
        "Enter Second Sequence",
        value="GCATGCU"
    )

alignment_type = st.selectbox(
    "Choose Alignment Type",
    ["Global Alignment", "Local Alignment"]
)

# SCORING
MATCH = 1
MISMATCH = -1
GAP = -2

# FUNCTION
def align_sequences(seq1, seq2, local=False):

    rows = len(seq1) + 1
    cols = len(seq2) + 1

    matrix = np.zeros((rows, cols), dtype=int)

    # INITIALIZATION
    if not local:

        for i in range(rows):
            matrix[i][0] = i * GAP

        for j in range(cols):
            matrix[0][j] = j * GAP

    # FILL MATRIX
    max_pos = (0, 0)
    max_score = 0

    for i in range(1, rows):

        for j in range(1, cols):

            match_score = (
                MATCH if seq1[i-1] == seq2[j-1]
                else MISMATCH
            )

            diagonal = matrix[i-1][j-1] + match_score
            up = matrix[i-1][j] + GAP
            left = matrix[i][j-1] + GAP

            if local:
                matrix[i][j] = max(0, diagonal, up, left)
            else:
                matrix[i][j] = max(diagonal, up, left)

            if local and matrix[i][j] > max_score:
                max_score = matrix[i][j]
                max_pos = (i, j)

    # TRACEBACK
    if local:
        i, j = max_pos
    else:
        i, j = len(seq1), len(seq2)

    align1 = ""
    align2 = ""

    while i > 0 and j > 0:

        score = matrix[i][j]
        diag = matrix[i-1][j-1]
        up = matrix[i-1][j]
        left = matrix[i][j-1]

        match_score = (
            MATCH if seq1[i-1] == seq2[j-1]
            else MISMATCH
        )

        if local and score == 0:
            break

        if score == diag + match_score:

            align1 = seq1[i-1] + align1
            align2 = seq2[j-1] + align2

            i -= 1
            j -= 1

        elif score == up + GAP:

            align1 = seq1[i-1] + align1
            align2 = "-" + align2

            i -= 1

        else:

            align1 = "-" + align1
            align2 = seq2[j-1] + align2

            j -= 1

    return matrix, align1, align2

# BUTTON
if st.button("🧪 Run Alignment"):

    local = alignment_type == "Local Alignment"

    matrix, align1, align2 = align_sequences(
        seq1,
        seq2,
        local
    )

    # METRICS
    c1, c2, c3 = st.columns(3)

    with c1:
        st.markdown(f"""
        <div class="metric">
            <div class="metric-number">
                {len(seq1)}
            </div>

            <div class="metric-label">
                Sequence 1 Length
            </div>
        </div>
        """, unsafe_allow_html=True)

    with c2:
        st.markdown(f"""
        <div class="metric">
            <div class="metric-number">
                {len(seq2)}
            </div>

            <div class="metric-label">
                Sequence 2 Length
            </div>
        </div>
        """, unsafe_allow_html=True)

    with c3:
        st.markdown(f"""
        <div class="metric">
            <div class="metric-number">
                {matrix.max()}
            </div>

            <div class="metric-label">
                Alignment Score
            </div>
        </div>
        """, unsafe_allow_html=True)

    # MATRIX
    st.subheader("📊 Score Matrix")

    df = pd.DataFrame(
        matrix,
        columns=["-"] + list(seq2),
        index=["-"] + list(seq1)
    )

    st.dataframe(df)

    # ALIGNMENT
    st.markdown("""
    <div class="result-box">
    """, unsafe_allow_html=True)

    st.subheader("🧬 Resulting Alignment")

    st.markdown(
        f"""
        <div class="alignment">
        {align1}<br>
        {align2}
        </div>
        """,
        unsafe_allow_html=True
    )

    st.markdown("</div>", unsafe_allow_html=True)
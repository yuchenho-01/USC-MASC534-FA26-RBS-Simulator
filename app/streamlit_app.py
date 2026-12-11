"""Team entry point: python -m streamlit run app/streamlit_app.py."""
from pathlib import Path
import sys

import streamlit as st

APP = Path(__file__).resolve().parent
sys.path.insert(0, str(APP))
sys.path.insert(0, str(APP.parent / "src"))

st.set_page_config(page_title="RBS simulator", layout="wide")
st.session_state["rbs.integrated"] = True

selected = st.navigation([
    st.Page("pages/1_Forward.py", title="Forward simulation", default=True),
    st.Page("pages/2_Thickness_and_Composition.py", title="Thickness and composition"),
    st.Page("pages/3_Detection_Limit.py", title="Detection limit"),
    st.Page("pages/4_Case_Studies.py", title="Case Studies"),
])
with st.sidebar:
    with st.expander("Team checks before release"):
        st.write("Confirm the demonstration charge state, the recorded dose unit and detector solid angle.")
        st.write("Confirm the final team branch and whether to enable screening in the joint comparison.")
        st.write("For measured detection limits, check the window and how the blank background was estimated.")
selected.run()

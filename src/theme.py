"""
Shared visual styling and top-bar controls for the ProFA pages.

READABILITY_CSS keeps the existing font family and text alignment and only
makes text clearer: solid black text instead of grey, slightly larger body
text, bold headings and key values, and stronger table lines.

DARK_CSS is layered on top of READABILITY_CSS when the dark-mode switch in the
top bar is on. The choice is kept in the session and in the page address
(?theme=dark), so the tutorial tab and page reloads use the same mode.
"""

import streamlit as st

BASE_FONT_CSS = """
    * {
        font-family: 'Courier New', monospace !important;
    }
"""

HIDE_STREAMLIT_CHROME_CSS = """
    .stApp > header[data-testid="stHeader"],
    [data-testid="stStatusWidget"] {
        display: none !important;
    }
"""

READABILITY_CSS = """
    /* ---- Readability: solid black text, bold only for headings and key values ---- */
    .stApp {
        color: #000000;
    }

    /* Courier New has very thin strokes; a hairline stroke makes normal text
       render solid black instead of greyish, without making it bold */
    .stApp p, .stApp li, .stApp td, .stApp label, .stApp span, .stApp small,
    .stApp summary, .stApp a {
        -webkit-text-stroke: 0.25px currentColor;
    }

    /* Body text */
    .stMarkdown, .stMarkdown p, .stMarkdown li {
        font-size: 1rem !important;
        color: #000000 !important;
        line-height: 1.6;
    }

    /* Headings: bold and black */
    h1, h2, h3, h4,
    [data-testid="stHeading"] h2, [data-testid="stHeading"] h3 {
        color: #000000 !important;
        font-weight: bold !important;
    }

    /* Metric labels: normal weight, black; metric values: large, bold, black */
    [data-testid="stMetricLabel"], [data-testid="stMetricLabel"] p {
        color: #000000 !important;
        opacity: 1 !important;
        font-weight: normal !important;
        font-size: 0.95rem !important;
    }
    [data-testid="stMetricValue"], [data-testid="stMetricValue"] div {
        color: #000000 !important;
        font-weight: bold !important;
        font-size: 1.35rem !important;
        line-height: 1.4 !important;
    }

    /* Captions and help text: black, normal weight */
    [data-testid="stCaptionContainer"], [data-testid="stCaptionContainer"] p,
    .stCaption, small {
        color: #000000 !important;
        opacity: 1 !important;
        font-size: 0.92rem !important;
    }

    /* Widget labels and expander titles: black, normal weight */
    [data-testid="stWidgetLabel"] p,
    [data-testid="stCheckbox"] label p,
    [data-testid="stFileUploader"] label p {
        color: #000000 !important;
        font-size: 1rem !important;
        font-weight: normal !important;
    }
    [data-testid="stFileUploaderDropzoneInstructions"] span,
    [data-testid="stFileUploaderDropzoneInstructions"] small {
        color: #000000 !important;
        opacity: 1 !important;
    }
    [data-testid="stExpander"] summary p,
    [data-testid="stExpander"] summary span {
        color: #000000 !important;
        font-size: 1rem !important;
        font-weight: normal !important;
    }
    [data-testid="stExpander"] details {
        border: 1px solid #343a40 !important;
    }

    /* Alert boxes (info / success / warning / error) */
    [data-testid="stAlert"] p, [data-testid="stAlertContentInfo"] p,
    [data-testid="stAlertContentSuccess"] p {
        color: #000000 !important;
        font-size: 1rem !important;
    }

    /* Buttons: normal weight; outline buttons get a dark, visible border */
    .stButton button p, .stDownloadButton button p {
        font-size: 0.95rem !important;
    }
    .stButton button[kind="secondary"], .stDownloadButton button {
        border: 1.5px solid #343a40 !important;
        color: #000000 !important;
    }
    button[kind="primary"] p {
        color: #ffffff !important;
        -webkit-text-stroke: 0 !important;
    }

    /* Tutorial link button (plain HTML link styled as a button) */
    a.profa-nav-btn {
        display: block;
        text-align: center;
        padding: 6px 12px;
        border: 2px solid #000000;
        border-radius: 8px;
        color: #000000 !important;
        background: #ffffff;
        font-weight: bold;
        font-size: 1rem;
        text-decoration: none !important;
    }
    a.profa-nav-btn:hover {
        background: #e9ecef;
    }
    /* centre the tutorial button on the dark-mode switch: Streamlit gives
       text blocks a -16px bottom margin, which made the button sit 8px low */
    [data-testid="stMarkdownContainer"]:has(a.profa-nav-btn),
    [data-testid="stMarkdownContainer"]:has(a.profa-nav-btn) p {
        margin: 0 !important;
    }
    a.profa-nav-btn {
        height: 42px;
        line-height: 26px;
        box-sizing: border-box;
    }
    /* embedded frames (Back button) as blocks: no extra baseline space below */
    [data-testid="stIFrame"] {
        display: block;
    }

    /* Links in text (e-mail address): black and underlined */
    .stMarkdown a:not(.profa-nav-btn) {
        color: #000000 !important;
        text-decoration: underline !important;
    }
    /* hide the empty helper frame that names the tool tab */
    [data-testid="stElementContainer"]:has(iframe[height="0"]) {
        display: none;
    }

    /* Tutorial and back-link buttons: dark outline, black text */
    [data-testid="stLinkButton"] a,
    [data-testid="stPageLink"] a {
        border: 2px solid #000000 !important;
        border-radius: 8px !important;
        color: #000000 !important;
        background: #ffffff !important;
        justify-content: center;
    }
    [data-testid="stLinkButton"] a p,
    [data-testid="stPageLink"] a p,
    [data-testid="stPageLink"] a span {
        color: #000000 !important;
        font-weight: bold !important;
        font-size: 1rem !important;
    }
    [data-testid="stLinkButton"] a:hover,
    [data-testid="stPageLink"] a:hover {
        background: #e9ecef !important;
    }

    /* Result tables: dark, crisp outlines on a bright background */
    .profa-table-wrap {
        border: 1.5px solid #212529 !important;
    }
    table.profa-table {
        font-size: 0.95rem !important;
        color: #000000 !important;
        background: #ffffff;
    }
    table.profa-table th {
        background: #f1f3f5 !important;
        color: #000000 !important;
        font-weight: bold !important;
    }
    table.profa-table th, table.profa-table td {
        border: 1px solid #495057 !important;
    }
    table.profa-table tbody tr:nth-child(even) td {
        background: #ffffff !important;
    }

    /* Help (?) icons: solid outline instead of 60% black */
    [data-testid="stTooltipHoverTarget"] svg,
    [data-testid="stTooltipHoverTarget"] svg * {
        stroke: #000000 !important;
    }

    /* Text boxes (sequence display): solid black text, also when read-only */
    .stApp textarea, .stApp input {
        color: #000000 !important;
        -webkit-text-fill-color: #000000 !important;
        opacity: 1 !important;
    }

    /* Inline code (file names, addresses) */
    .stMarkdown code {
        color: #000000 !important;
        background: #eef0f2 !important;
        font-size: 0.95rem !important;
    }

    /* Markdown tables (tutorial page): same dark outlines */
    .stMarkdown table {
        border-collapse: collapse;
        width: 100%;
        border: 1.5px solid #212529;
    }
    .stMarkdown table th, .stMarkdown table td {
        border: 1px solid #495057;
        padding: 6px 10px;
        color: #000000;
        font-size: 0.95rem;
        vertical-align: top;
        background: #ffffff;
    }
    .stMarkdown table th {
        background: #f1f3f5;
        font-weight: bold;
    }
"""

DARK_CSS = """
    /* ---- Dark mode (layered on top of READABILITY_CSS) ---- */
    .stApp, [data-testid="stAppViewContainer"], [data-testid="stMain"],
    [data-testid="stBottomBlockContainer"] {
        background: #0e1117 !important;
    }
    /* :not(#profa-dark) raises priority above the light-mode label rules */
    .stApp:not(#profa-dark), .stApp *:not(#profa-dark) {
        color: #f1f3f5 !important;
    }
    button[kind="primary"] p:not(#profa-dark) {
        color: #ffffff !important;
    }

    /* Upload box, info boxes, expanders */
    [data-testid="stFileUploaderDropzone"] {
        background: #262730 !important;
        border: 1px solid #adb5bd !important;
    }
    [data-testid="stAlertContainer"], [data-testid="stAlert"] > div {
        background: #1c2c3f !important;
    }
    [data-testid="stExpander"] details {
        border: 1px solid #adb5bd !important;
        background: #0e1117 !important;
    }
    [data-testid="stExpander"] summary:hover {
        background: #262730 !important;
    }

    /* Buttons */
    .stButton button[kind="secondary"], .stDownloadButton button {
        background: #262730 !important;
        border: 1.5px solid #ced4da !important;
    }
    [data-testid="stLinkButton"] a, [data-testid="stPageLink"] a {
        background: #0e1117 !important;
        border: 2px solid #f1f3f5 !important;
    }
    a.profa-nav-btn {
        background: #0e1117 !important;
        border: 2px solid #f1f3f5 !important;
    }
    a.profa-nav-btn:hover {
        background: #262730 !important;
    }
    [data-testid="stLinkButton"] a:hover, [data-testid="stPageLink"] a:hover {
        background: #262730 !important;
    }

    /* Result tables */
    .profa-table-wrap {
        border: 1.5px solid #ced4da !important;
    }
    table.profa-table, table.profa-table td,
    table.profa-table tbody tr:nth-child(even) td {
        background: #0e1117 !important;
    }
    table.profa-table th {
        background: #262730 !important;
    }
    table.profa-table th, table.profa-table td {
        border: 1px solid #868e96 !important;
    }

    /* Tutorial tables and inline code */
    .stMarkdown table {
        border: 1.5px solid #ced4da !important;
    }
    .stMarkdown table th, .stMarkdown table td {
        background: #0e1117 !important;
        border: 1px solid #868e96 !important;
    }
    .stMarkdown table th {
        background: #262730 !important;
    }
    .stMarkdown code {
        background: #262730 !important;
    }

    /* Upload button, text boxes, help icons */
    [data-testid="stFileUploaderDropzone"] button {
        background: #0e1117 !important;
        border: 1.5px solid #ced4da !important;
    }
    .stApp textarea, .stApp input,
    [data-baseweb="textarea"], [data-baseweb="base-input"], [data-baseweb="input"] {
        background: #262730 !important;
        color: #f1f3f5 !important;
        -webkit-text-fill-color: #f1f3f5 !important;
        border-color: #adb5bd !important;
    }
    .stApp svg:not(#profa-dark) {
        color: #f1f3f5 !important;
    }
    [data-testid="stTooltipHoverTarget"] svg:not(#profa-dark),
    [data-testid="stTooltipHoverTarget"] svg *:not(#profa-dark) {
        stroke: #f1f3f5 !important;
    }

    /* Rules and section underlines */
    hr {
        border-color: #495057 !important;
    }
    h3 {
        border-color: #f1f3f5 !important;
    }

    /* Distance matrices are drawn on a canvas; invert them to match */
    [data-testid="stDataFrame"] {
        filter: invert(0.92) hue-rotate(180deg);
    }
"""


# The dark-mode choice is stored under a plain session key (not a widget key),
# because Streamlit discards widget state when the user moves between pages.
_DARK_KEY = "profa_dark_mode"
_TOGGLE_KEY = "profa_dark_mode_toggle"


def is_dark_mode() -> bool:
    """Current mode: the session setting, or ?theme=dark in the address on first load"""
    if _DARK_KEY not in st.session_state:
        st.session_state[_DARK_KEY] = st.query_params.get("theme") == "dark"
    dark = st.session_state[_DARK_KEY]
    # keep the address in step (page links drop it), so reloads and new tabs agree
    wanted = "dark" if dark else "light"
    if st.query_params.get("theme") != wanted:
        st.query_params["theme"] = wanted
    return dark


def _on_toggle_change():
    st.session_state[_DARK_KEY] = st.session_state[_TOGGLE_KEY]
    st.query_params["theme"] = "dark" if st.session_state[_DARK_KEY] else "light"


def page_css(dark: bool) -> str:
    """Readability styles, plus dark-mode styles when dark mode is on"""
    return READABILITY_CSS + (DARK_CSS if dark else "")


TUTORIAL_TAB = "profa_tutorial"   # name of the single browser tab used for the tutorial
TOOL_TAB = "profa_tool"


def _colors(dark: bool):
    return ("#f1f3f5", "#0e1117", "#262730") if dark else ("#000000", "#ffffff", "#e9ecef")


def _tutorial_link(dark: bool):
    """Tool page: link that always opens the tutorial in the same tutorial tab"""
    url = f"./Tutorial?theme={'dark' if dark else 'light'}"
    st.markdown(
        f'<a class="profa-nav-btn" href="{url}" target="{TUTORIAL_TAB}" '
        f'title="Opens a step-by-step guide to the tool in a separate tab">📖 How to use ProFA</a>',
        unsafe_allow_html=True
    )


def back_to_tool_button(dark: bool):
    """
    Tutorial page: "Back to ProFA".
    If the tutorial was opened from a tool tab that is still open, the tool tab
    takes over this tab's light/dark choice and the tutorial tab closes, so the
    user returns to the existing tool tab with its results. Otherwise the tool
    opens in this same tab. No new tab is ever created.
    """
    import streamlit.components.v1 as components
    fg, bg, hover = _colors(dark)
    mode = "dark" if dark else "light"
    components.html(f"""
<style>
  html, body {{ margin: 0; padding: 0; background: transparent; }}
  button {{
    width: 100%; height: 42px; cursor: pointer; display: block;
    font-family: 'Courier New', monospace; font-weight: bold; font-size: 16px;
    color: {fg}; background: {bg}; border: 2px solid {fg}; border-radius: 8px;
    -webkit-text-stroke: 0.25px {fg};
  }}
  button:hover {{ background: {hover}; }}
</style>
<button id="back" type="button">← Back to ProFA</button>
<script>
  const win = window.parent;
  try {{ win.name = "{TUTORIAL_TAB}"; }} catch (e) {{}}
  function openToolHere() {{
    const target = new URL("./?theme={mode}", win.location.href).href;
    const a = win.document.createElement("a");     // navigation started by the page itself
    a.href = target; a.target = "_self";
    win.document.body.appendChild(a); a.click();
  }}
  document.getElementById("back").addEventListener("click", function () {{
    let tool = null;
    try {{
      tool = win.opener;
      if (!tool || tool.closed || tool.location.origin !== win.location.origin) tool = null;
    }} catch (e) {{ tool = null; }}
    if (!tool) {{ openToolHere(); return; }}
    try {{
      const sw = tool.document.querySelector('[data-testid="stCheckbox"] input');
      if (sw && sw.checked !== {str(dark).lower()}) sw.click();   // carry the mode back
    }} catch (e) {{}}
    try {{ tool.focus(); }} catch (e) {{}}
    try {{ (new win.Function("window.close();"))(); }} catch (e) {{}}
  }});
</script>
""", height=42)


def _name_tool_tab():
    """
    Tool page helper (invisible): names this tab, so the tutorial link never
    replaces it, and lets the tutorial link reuse a single tutorial tab.
    Streamlit marks links rel="noopener", which forces a new tab on every click
    and hides the tool tab from the tutorial; the helper removes that marker
    from the tutorial link (and keeps it removed when the page redraws).
    """
    import streamlit.components.v1 as components
    components.html(f"""
<script>
  const win = window.parent;
  try {{
    if (win.name !== "{TOOL_TAB}") win.name = "{TOOL_TAB}";
    const fix = () => win.document.querySelectorAll("a.profa-nav-btn[rel]")
                         .forEach(a => a.removeAttribute("rel"));
    fix();
    // open the tutorial with window.open (in the page's own context), so the
    // single tutorial tab is reused and can close itself again later
    const handler = new win.Function("e", `
      const a = e.target.closest("a.profa-nav-btn");
      if (!a) return;
      e.preventDefault();
      const w = window.open(a.href, "{TUTORIAL_TAB}");
      if (w) w.focus();
    `);
    if (win.__profaLinkClick) win.document.removeEventListener("click", win.__profaLinkClick, true);
    win.__profaLinkClick = handler;
    win.document.addEventListener("click", handler, true);
    if (win.__profaLinkObserver) win.__profaLinkObserver.disconnect();
    win.__profaLinkObserver = new win.MutationObserver(fix);
    win.__profaLinkObserver.observe(win.document.body, {{ childList: true, subtree: true, attributes: true, attributeFilter: ["rel"] }});
  }} catch (e) {{}}
</script>
""", height=0)


def top_bar(dark: bool, page_kind: str = "tool"):
    """
    Top right of the page: navigation button on the left, dark-mode switch on the right.
    page_kind "tool": tutorial link (one tutorial tab); "tutorial": back to the tool tab.
    """
    _, link_col, toggle_col = st.columns([5, 1.7, 1.3], vertical_alignment="center")
    with link_col:
        if page_kind == "tool":
            _tutorial_link(dark)
            _name_tool_tab()
        else:
            back_to_tool_button(dark)
    with toggle_col:
        # re-sync the switch with the stored choice on every run, then draw it
        st.session_state[_TOGGLE_KEY] = st.session_state[_DARK_KEY]
        st.toggle("🌙 Dark mode", key=_TOGGLE_KEY, on_change=_on_toggle_change)

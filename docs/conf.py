"""Sphinx configuration for the cptp documentation site.

Build it from the repository root (see DEVELOPMENT.md):

    uv run --only-group docs sphinx-build -W -b html docs build/docs/html

The C++ reference needs `doxygen` on PATH; this file runs it on the
user-facing headers before Sphinx reads the pages. The ctest test docs_build
names the binary in CPTP_DOXYGEN and its output directory, in the build
directory, in CPTP_DOXYGEN_OUT.
"""

import html
import os
import re
import shutil
import struct
import subprocess
from collections.abc import Iterable, Iterator
from pathlib import Path
from typing import Any

from pygments.lexers.shell import BashLexer
from pygments.token import (
    Comment,
    Keyword,
    Name,
    Operator,
    Punctuation,
    String,
    Text,
    Whitespace,
    _TokenType,
    is_token_subtype,
)
from sphinx.application import Sphinx
from sphinx.builders.html import StandaloneHTMLBuilder
from sphinx.environment import BuildEnvironment

ROOT = Path(__file__).resolve().parent.parent


def _describe() -> str:
    """The version the site is built from, for the sidebar and llms.txt.

    On a release tag, the tag (v0.3.0); after one, the last tag, a "+" and
    the short commit: v0.2.0+ (<hash>). Git is asked only when this checkout
    is the repository's root, never an enclosing one's. The docs workflow
    checks out the full history, without which git knows no tags:
    CMakeLists.txt's project(VERSION) then stands in for the tag, and
    without git (or outside the cptp repository) it is the version.
    """
    cmake = (ROOT / "CMakeLists.txt").read_text()
    project = re.search(r"project\(cptp VERSION ([0-9.]+)", cmake)
    fallback = f"v{project[1]}" if project else "unknown version"

    def git(*args: str) -> str:
        try:
            return subprocess.run(
                ["git", *args], cwd=ROOT, capture_output=True, text=True, check=True
            ).stdout.strip()
        except (OSError, subprocess.CalledProcessError):
            return ""

    top = git("rev-parse", "--show-toplevel")
    if not top or Path(top).resolve() != ROOT:
        return fallback
    described = git("describe", "--tags", "--match", "v[0-9]*", "--always")
    if after := re.fullmatch(r"(.+)-\d+-g([0-9a-f]+)", described):
        return f"{after[1]}+ ({after[2]})"
    if re.fullmatch(r"[0-9a-f]+", described):  # no tag in the history
        return f"{fallback}+ ({described})"
    return described or fallback


# The one configure found, unless it has gone since: then PATH's.
DOXYGEN = os.environ.get("CPTP_DOXYGEN", "")
if not os.path.isfile(DOXYGEN):
    DOXYGEN = shutil.which("doxygen") or ""
DOXYGEN_OUT = Path(os.environ.get("CPTP_DOXYGEN_OUT") or ROOT / "build" / "docs" / "doxygen")

# The user-facing C++ headers; the rest of src/ is internal. The push paths in
# .github/workflows/docs.yml list them too, so a change to one redeploys.
CPP_HEADERS = [
    "src/model/model.h",
    "src/model/resource.h",
    "src/core/problem.h",
    "src/core/solution.h",
    "src/core/io.h",
]

DOXYGEN_CONFIG = f"""
PROJECT_NAME     = cptp
INPUT            = {" ".join(f'"{ROOT / h}"' for h in CPP_HEADERS)}
STRIP_FROM_PATH  = "{ROOT / "src"}"
OUTPUT_DIRECTORY = "{DOXYGEN_OUT}"
EXTRACT_ALL      = YES
GENERATE_XML     = YES
GENERATE_HTML    = NO
GENERATE_LATEX   = NO
QUIET            = YES
WARN_IF_UNDOCUMENTED = NO
"""

if not DOXYGEN:
    raise RuntimeError("the docs build needs doxygen on PATH for the C++ reference")
DOXYGEN_OUT.mkdir(parents=True, exist_ok=True)
subprocess.run([DOXYGEN, "-"], input=DOXYGEN_CONFIG, text=True, check=True, cwd=ROOT)

project = "cptp"
author = "Simon Spoorendonk"
copyright = "2026, Simon Spoorendonk"
release = _describe()
# The short form: the release's number, or that of the last tag.
_number = re.search(r"\d+\.\d+\.\d+", release)
version = _number[0] if _number else release

extensions = [
    "myst_parser",
    "sphinx.ext.napoleon",
    "breathe",
    "autoapi.extension",
    "sphinx_llms_txt",
    "sphinxext.opengraph",
    "sphinxcontrib.pseudocode",
]

# The method page's {pcode} blocks: pseudocode.js typesets them with MathJax
# 3's tex2chtml, which MathJax 4 (Sphinx 9's default) no longer has, and the
# extension names each block's element by its number, so numfig is on (and
# only those blocks are numbered: see _name_pseudocode and _number_only_pseudocode).
# Every math script and font is served from _static, none from a CDN:
# - _static/mathjax/: MathJax 3.2.2, es5/tex-chtml.js, its CommonHTML fonts
#   (es5/output/chtml/fonts/woff-v2/, where tex-chtml.js looks for them,
#   relative to itself) and LICENSE, from
#   https://registry.npmjs.org/mathjax/-/mathjax-3.2.2.tgz, sha1
#   c754d7b46a679d7f3fa03543d6b8bf124ddf9f6b. Not the SVG build: pseudocode.js
#   calls tex2chtml, which only the CommonHTML output defines. Only the
#   built-in TeX macros work: an extension MathJax loads on demand (\color,
#   \boldsymbol, mathtools, ...) is not vendored and shows the block's source.
# - _static/pseudocode/: pseudocode.js 2.4.1 (build/pseudocode.js,
#   build/pseudocode.min.css and LICENSE from
#   https://registry.npmjs.org/pseudocode/-/pseudocode-2.4.1.tgz, sha1
#   603be2a345786dd56af3411bd240627dac5f3ac0), the CSS without its @import of
#   KaTeX's CSS from cdnjs: fonts.css gives the KaTeX font names it uses to
#   MathJax's fonts instead, and colors.css its black rules the text's colour.
#   fallback.js shows a block's LaTeX source when rendering it throws.
# The extension loads pseudocode.js from jsDelivr's @latest; _use_local_pseudocode
# swaps in these files.
mathjax_path = "mathjax/tex-chtml.js"
numfig = True
PSEUDOCODE_CDN = "https://cdn.jsdelivr.net/npm/pseudocode@"
PSEUDOCODE_JS = ["pseudocode/pseudocode.js", "pseudocode/fallback.js"]
PSEUDOCODE_CSS = [
    "pseudocode/pseudocode.min.css",
    "pseudocode/fonts.css",
    "pseudocode/colors.css",
]

html_theme = "furo"
# Furo shows it in the sidebar, under the logo.
html_title = f"cptp {release}"
html_baseurl = "https://spoorendonk.dk/cptp/"

# The site's identity: an accent colour, and a logo and favicon cut from the
# landing page's figure. figures/make_tour.py draws the figure and the logos
# in these colours, and the favicon in FAVICON_ACCENT, a teal between them;
# figures/make_card.py paints the link cards' panel in ACCENT_LIGHT. Change
# them there too.
ACCENT_LIGHT = "#0f766e"
ACCENT_DARK = "#2dd4bf"
# GitHub's mark (Octicons mark-github-16), in the text's colour.
GITHUB_ICON = (
    '<svg stroke="currentColor" fill="currentColor" stroke-width="0" viewBox="0 0 16 16">'
    '<path fill-rule="evenodd" d="M8 0C3.58 0 0 3.58 0 8c0 3.54 2.29 6.53 5.47 7.59'
    ".4.07.55-.17.55-.38 0-.19-.01-.82-.01-1.49-2.01.37-2.53-.49-2.69-.94"
    "-.09-.23-.48-.94-.82-1.13-.28-.15-.68-.52-.01-.53.63-.01 1.08.58 1.23.82"
    ".72 1.21 1.87.87 2.33.66.07-.52.28-.87.51-1.07-1.78-.2-3.64-.89-3.64-3.95"
    " 0-.87.31-1.59.82-2.15-.08-.2-.36-1.02.08-2.12 0 0 .67-.21 2.2.82"
    ".64-.18 1.32-.27 2-.27.68 0 1.36.09 2 .27 1.53-1.04 2.2-.82 2.2-.82"
    ".44 1.1.16 1.92.08 2.12.51.56.82 1.27.82 2.15 0 3.07-1.87 3.75-3.65 3.95"
    ".29.25.54.73.54 1.48 0 1.07-.01 1.93-.01 2.2 0 .21.15.46.55.38"
    'A8.013 8.013 0 0 0 16 8c0-4.42-3.58-8-8-8z"></path></svg>'
)
GITHUB_URL = "https://github.com/spoorendonk/cptp"
# The author's other projects, the Code page of spoorendonk.dk, behind an
# outward arrow: the link leaves this site.
RELATED_URL = "https://spoorendonk.dk/code/"
RELATED_ICON = (
    '<svg fill="none" stroke="currentColor" stroke-width="1.3" stroke-linecap="round"'
    ' stroke-linejoin="round" viewBox="0 0 16 16"><path d="M5 3h8v8M13 3 3 13"></path></svg>'
)
# The links back to the repository and to the other projects, at the top of
# the sidebar on every page. The list is Furo's own (`sidebars` in its
# theme.conf), with sidebar/github.html and sidebar/related-work.html added
# under the logo.
templates_path = ["_templates"]
html_context = {
    "github_url": GITHUB_URL,
    "github_icon": GITHUB_ICON,
    "related_url": RELATED_URL,
    "related_icon": RELATED_ICON,
}
html_sidebars = {
    "**": [
        "sidebar/brand.html",
        "sidebar/github.html",
        "sidebar/related-work.html",
        "sidebar/search.html",
        "sidebar/scroll-start.html",
        "sidebar/navigation.html",
        "sidebar/ethical-ads.html",
        "sidebar/scroll-end.html",
        "sidebar/variant-selector.html",
    ]
}
html_theme_options = {
    # The same links in the footer: a phone shows the sidebar only once it is
    # opened. Not Furo's source_repository: that adds edit links, which the
    # generated API pages have no source file for.
    "footer_icons": [
        {
            "name": "GitHub",
            "url": GITHUB_URL,
            "html": GITHUB_ICON,
            "class": "",
        },
        {
            "name": "Related work",
            "url": RELATED_URL,
            "html": RELATED_ICON,
            "class": "",
        },
    ],
    "light_css_variables": {
        "color-brand-primary": ACCENT_LIGHT,
        "color-brand-content": ACCENT_LIGHT,
    },
    "dark_css_variables": {
        "color-brand-primary": ACCENT_DARK,
        "color-brand-content": ACCENT_DARK,
    },
    "light_logo": "logo-light.svg",
    "dark_logo": "logo-dark.svg",
}
# The logos and the link-preview card are named one by one, so that _static
# gets no copy of the script; docs/_static holds the vendored MathJax and
# pseudocode.js, and math.css.
html_static_path = [
    "_static",
    "figures/logo-light.svg",
    "figures/logo-dark.svg",
    "figures/tour-card.png",
]
html_favicon = "figures/favicon.svg"
# _static/math.css: no vertical scrollbar on tall display math.
html_css_files = ["math.css"]

# The site in a sentence: the landing page's description in link previews and
# search results, and llms.txt's summary: one sentence, where the page's own
# first paragraph, which they would take otherwise, is the README's intro.
SUMMARY = (
    "cptp is a branch-and-cut solver for the Capacitated Profitable Tour Problem, "
    "with its open s-t path variant and several capacity rows: a C++ library, "
    "a command-line solver and Python bindings, on HiGHS."
)

# Open Graph tags, so that a link to the site shows a card on LinkedIn and
# elsewhere. The image is a PNG, as they render no SVG; figures/make_card.py
# draws it, and its size is read from its PNG header.
CARD = ROOT / "docs" / "figures" / "tour-card.png"
CARD_WIDTH, CARD_HEIGHT = struct.unpack(">II", CARD.read_bytes()[16:24])
ogp_site_url = html_baseurl
ogp_site_name = "cptp"
ogp_image = "_static/tour-card.png"
ogp_image_alt = (
    "cptp: branch-and-cut for the Capacitated Profitable Tour Problem, "
    "beside the optimal tour of an instance."
)
ogp_custom_meta_tags = (
    f'<meta property="og:image:width" content="{CARD_WIDTH}" />',
    f'<meta property="og:image:height" content="{CARD_HEIGHT}" />',
    '<meta name="twitter:card" content="summary_large_image" />',
)


def _describe_landing_page(
    app: Sphinx, pagename: str, templatename: str, context: dict[str, Any], doctree: Any
) -> None:
    """Give the root page SUMMARY as its description, and the site's URL.

    Runs before sphinxext-opengraph's handler, which reads the page's metadata
    for og: overrides and adds no description meta tag where one exists. The
    canonical link (`pageurl`) names the root too, as og:url does.
    """
    if pagename != app.config.root_doc:
        return
    context["pageurl"] = html_baseurl
    context["meta"] = {
        **(context.get("meta") or {}),
        "og:description": SUMMARY,
        "og:url": html_baseurl,
    }
    context["metatags"] += f'<meta name="description" content="{html.escape(SUMMARY)}" />\n'


class _CommandState:
    """Where CommandBashLexer is in a command line, token by token."""

    STARTS = {"&&", "||", ";", "|", "&", "(", "{", "do", "then", "else", "elif"}
    STARTS |= {"if", "while", "until", "!"}
    FLAG = re.compile(r"--?[A-Za-z][\w.-]*")
    NAME = re.compile(r"[A-Za-z_]\w*")

    def __init__(self) -> None:
        self.start = True  # the next word is a command
        self.assigning = False  # in a leading VAR=value, the command after it
        self.outer: list[bool] = []  # `assigning` outside each open $( or backtick
        self.backtick = False

    def mark(self, token: _TokenType, value: str) -> _TokenType:
        """The token to show for BashLexer's `token`."""
        if is_token_subtype(token, Whitespace) or is_token_subtype(token, Comment):
            self.start = self.start or "\n" in value
            self.assigning = False  # a blank ends VAR=value; `start` is still set
        elif self._nest(token, value):
            pass
        elif value in self.STARTS and token in (Operator, Punctuation, Keyword):
            self.start, self.assigning = True, False
        elif self.assigning:
            pass
        elif self.start and token is Name.Variable and self.NAME.fullmatch(value):
            self.assigning = True  # VAR=value: still before the command
        elif self.start:
            self.start = False
            return Name.Function if token is Text else token
        elif token is Text and self.FLAG.fullmatch(value):
            return Name.Attribute
        return token

    def _nest(self, token: _TokenType, value: str) -> bool:
        """Open or close a `$(...)` or backtick substitution, else False."""
        opens = (token is Keyword and value == "$(") or (
            token is String.Backtick and not self.backtick
        )
        closes = (token is Keyword and value == ")" and bool(self.outer)) or (
            token is String.Backtick and self.backtick
        )
        if token is String.Backtick:
            self.backtick = not self.backtick
        if opens:
            self.outer.append(self.assigning)
            self.start, self.assigning = True, False
        elif closes:
            # A command follows only a substitution inside an assignment.
            self.start = self.assigning = self.outer.pop() if self.outer else False
        return opens or closes


class CommandBashLexer(BashLexer):
    """Pygments' bash lexer, also marking command names and options.

    The command at the start of each command (after a newline, `;`, `|`,
    `&&`, `||`, `do`, `then` ..., after leading `VAR=value` assignments, and
    inside `$(...)` and backticks) becomes Name.Function, and a word such as
    `--flag` or `-f` Name.Attribute; everything else, text and offsets
    included, is BashLexer's. Register it as `bash` in setup():
    `app.add_lexer("bash", CommandBashLexer)`.
    """

    name = "Bash (commands)"

    def get_tokens_unprocessed(
        self, text: str, stack: Iterable[str] = ("root",)
    ) -> Iterator[tuple[int, _TokenType, str]]:
        state = _CommandState()
        for index, token, value in super().get_tokens_unprocessed(text, stack):
            yield index, state.mark(token, value), value


def _name_pseudocode(app: Sphinx, doctree: Any) -> None:
    """Give each {pcode} block an id: numfig numbers only nodes that have one."""
    std = app.env.domains.standard_domain
    for node in doctree.findall():
        if std.get_enumerable_node_type(node) == "pseudocode" and not node["ids"]:
            doctree.set_id(node)


def _number_only_pseudocode(app: Sphinx, env: BuildEnvironment) -> list[str]:
    """Drop every number numfig gave but the pseudocode blocks' (no "Fig. 1").

    Runs after Sphinx's own env-get-updated handler, which assigns them.
    """
    for numbers in env.toc_fignumbers.values():
        for figtype in [k for k in numbers if k != "pseudocode"]:
            del numbers[figtype]
    return []


def _use_local_pseudocode(app: Sphinx) -> None:
    """Load pseudocode.js from _static, not the CDN sphinxcontrib-pseudocode names.

    Runs after the extension's builder-inited handler, which registers the CDN
    files; the HTML builder then rereads the registry.
    """
    registry = app.registry
    js = [f for f in registry.js_files if not (f[0] or "").startswith(PSEUDOCODE_CDN)]
    css = [f for f in registry.css_files if not f[0].startswith(PSEUDOCODE_CDN)]
    if len(js) == len(registry.js_files) or len(css) == len(registry.css_files):
        raise RuntimeError(f"sphinxcontrib-pseudocode no longer loads {PSEUDOCODE_CDN}*")
    registry.js_files, registry.css_files = js, css
    for js_file in PSEUDOCODE_JS:
        app.add_js_file(js_file)
    for css_file in PSEUDOCODE_CSS:
        app.add_css_file(css_file)
    if isinstance(app.builder, StandaloneHTMLBuilder):
        app.builder.init_js_files()
        app.builder.init_css_files()


def setup(app: Sphinx) -> None:
    app.connect("builder-inited", _use_local_pseudocode, priority=600)
    app.connect("html-page-context", _describe_landing_page, priority=400)
    app.connect("doctree-read", _name_pseudocode)
    app.connect("env-get-updated", _number_only_pseudocode, priority=900)
    app.add_lexer("bash", CommandBashLexer)


myst_enable_extensions = ["dollarmath", "amsmath"]
myst_heading_anchors = 3

breathe_projects = {"cptp": str(DOXYGEN_OUT / "xml")}
breathe_default_project = "cptp"
# Most members have no doc comment; list them anyway.
breathe_default_members = ("members", "undoc-members")

# Read statically from the committed stub and sources: the docs build does
# not compile the extension.
autoapi_dirs = [str(ROOT / "python" / "cptp")]
autoapi_file_patterns = ["*.pyi", "*.py"]
autoapi_ignore = ["*__main__*"]
autoapi_add_toctree_entry = False

llms_txt_summary = f"{SUMMARY} This is the documentation of cptp {release}."
# llms-full.txt concatenates the page sources, where the README's MyST
# include and the Breathe directives stay unexpanded: append what they render.
llms_txt_code_files = [f"+:../{f}" for f in ["README.md", *CPP_HEADERS]]
# For the same reason llms.txt links the rendered pages, not their sources.
llms_txt_uri_template = "{base_url}{docname}.html"

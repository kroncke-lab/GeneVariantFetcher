"""Keep every behavior-changing environment variable on a documented surface.

GVF has typed settings plus direct environment reads in runtime modules and
operator scripts.  An undocumented exported value can silently alter a run, so
every direct read must appear in ``.env.example`` or ``config/settings.py``.
The reverse holds too: a variable ``.env.example`` offers must be read by
something, or setting it silently does nothing.  Names are matched whole, so
``PROXY_HOST`` is not "documented" by ``GVF_EZPROXY_HOST``.
"""

from __future__ import annotations

import ast
import re
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
SCANNED_PACKAGES = (
    "pipeline",
    "harvesting",
    "config",
    "utils",
    "gene_literature",
    "cli",
    "scripts",
)

# Standard-library/toolchain configuration read but not defined by GVF.
EXTERNAL = frozenset(
    {
        "HOME",
        "PATH",
        "PWD",
        "TMPDIR",
        "USER",
        "USERPROFILE",
        "LOCALAPPDATA",
        "APPDATA",
        "XDG_CONFIG_HOME",
        "XDG_CACHE_HOME",
        "PYTHONPATH",
        "PYTHONHASHSEED",
        "PYTHONDONTWRITEBYTECODE",
        "VIRTUAL_ENV",
        "CI",
        "GITHUB_ACTIONS",
        "TERM",
        "COLUMNS",
        "NO_COLOR",
        "HTTP_PROXY",
        "HTTPS_PROXY",
        "NO_PROXY",
        "SSL_CERT_FILE",
        "REQUESTS_CA_BUNDLE",
        "LITELLM_LOG",
    }
)

ENV_NAME = re.compile(r"^[A-Z][A-Z0-9_]{2,}$")
# Env-reading helpers whose first argument is the variable name:
# get_env_bool, get_env_int, _env_float, _int_env, _positive_int_env, ...
ENV_HELPER = re.compile(r"(?:^|_)env(?:_|$)")
# An assignment line in .env.example, commented out or not: ``# NAME=value``.
ENV_EXAMPLE_ASSIGNMENT = re.compile(r"^\s*#?\s*([A-Z][A-Z0-9_]{2,})=", re.MULTILINE)


def _module_env_constants(tree: ast.Module) -> dict[str, str]:
    """Resolve module-level ``NAME = 'ENV_VAR'`` indirection."""
    constants: dict[str, str] = {}
    for node in tree.body:
        if not isinstance(node, ast.Assign):
            continue
        if not isinstance(node.value, ast.Constant) or not isinstance(
            node.value.value, str
        ):
            continue
        if not ENV_NAME.match(node.value.value):
            continue
        for target in node.targets:
            if isinstance(target, ast.Name):
                constants[target.id] = node.value.value
    return constants


def _env_name(node: ast.AST | None) -> str | None:
    if isinstance(node, ast.Constant) and isinstance(node.value, str):
        return node.value if ENV_NAME.match(node.value) else None
    return None


def _bound_env_names(tree: ast.Module) -> tuple[dict[str, set[str]], set[str]]:
    """Names that stand for env variables, and dicts copied from os.environ.

    Covers ``def f(var="NAME"): os.getenv(var)``, ``for key in ("A", "B"):
    os.environ.get(key)`` and ``env = os.environ.copy(); env.get("NAME")``.
    """
    bound: dict[str, set[str]] = {}
    environ_copies: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
            args = node.args
            positional = args.posonlyargs + args.args
            pairs = list(
                zip(positional[len(positional) - len(args.defaults) :], args.defaults)
            )
            pairs += list(zip(args.kwonlyargs, args.kw_defaults))
            for arg, default in pairs:
                if name := _env_name(default):
                    bound.setdefault(arg.arg, set()).add(name)
        elif (
            isinstance(node, ast.For)
            and isinstance(node.target, ast.Name)
            and isinstance(node.iter, (ast.Tuple, ast.List))
        ):
            names = {name for elt in node.iter.elts if (name := _env_name(elt))}
            if names:
                bound.setdefault(node.target.id, set()).update(names)
        elif isinstance(node, ast.Assign) and "environ" in ast.unparse(node.value):
            environ_copies.update(
                target.id for target in node.targets if isinstance(target, ast.Name)
            )
    return bound, environ_copies


def _env_reads(tree: ast.Module) -> set[str]:
    constants = _module_env_constants(tree)
    bound, environ_copies = _bound_env_names(tree)
    found: set[str] = set()

    def resolve(node: ast.AST) -> set[str]:
        if name := _env_name(node):
            return {name}
        if isinstance(node, ast.Name):
            if node.id in constants:
                return {constants[node.id]}
            return set(bound.get(node.id, ()))
        return set()

    for node in ast.walk(tree):
        if isinstance(node, ast.Call) and node.args:
            func = node.func
            attr = getattr(func, "attr", None)
            if attr in {"get", "getenv", "pop"}:
                value = ast.unparse(func.value) if hasattr(func, "value") else ""
                if "environ" in value or value == "os" or value in environ_copies:
                    found |= resolve(node.args[0])
            callee = attr if attr else getattr(func, "id", None)
            if callee and ENV_HELPER.search(callee):
                found |= resolve(node.args[0])
        if isinstance(node, ast.Subscript):
            target = ast.unparse(node.value) if hasattr(node, "value") else ""
            if "environ" in target or target in environ_copies:
                found |= resolve(node.slice)
    return found


def _settings_fields() -> dict[str, str]:
    """Map each env var a typed ``Settings`` field reads to the field's name.

    A field reads its ``validation_alias`` (a string or ``AliasChoices``), or
    its upper-cased name when it has none.
    """
    tree = ast.parse((REPO / "config" / "settings.py").read_text(encoding="utf-8"))
    settings = next(
        node
        for node in tree.body
        if isinstance(node, ast.ClassDef) and node.name == "Settings"
    )
    fields: dict[str, str] = {}
    for node in settings.body:
        if not isinstance(node, ast.AnnAssign) or not isinstance(node.target, ast.Name):
            continue
        name = node.target.id
        if name.startswith("_") or "ClassVar" in ast.unparse(node.annotation):
            continue
        aliases: list[str] = []
        if isinstance(node.value, ast.Call):
            for keyword in node.value.keywords:
                if keyword.arg not in {"validation_alias", "alias"}:
                    continue
                value = keyword.value
                if isinstance(value, ast.Constant) and isinstance(value.value, str):
                    aliases.append(value.value)
                elif isinstance(value, ast.Call):
                    aliases.extend(
                        arg.value
                        for arg in value.args
                        if isinstance(arg, ast.Constant) and isinstance(arg.value, str)
                    )
        for alias in aliases or [name.upper()]:
            fields[alias] = name
    return fields


def _scanned_sources() -> dict[Path, str]:
    return {
        path: path.read_text(encoding="utf-8")
        for package in SCANNED_PACKAGES
        for path in sorted((REPO / package).rglob("*.py"))
    }


def _whole_name(name: str) -> re.Pattern[str]:
    return re.compile(rf"(?<![A-Za-z0-9_]){re.escape(name)}(?![A-Za-z0-9_])")


def test_every_env_var_read_by_gvf_is_documented():
    env_example = (REPO / ".env.example").read_text(encoding="utf-8")
    settings_fields = _settings_fields()
    undocumented: dict[str, str] = {}

    for path, source in _scanned_sources().items():
        tree = ast.parse(source, filename=str(path))
        for name in _env_reads(tree):
            if name in EXTERNAL or name in undocumented:
                continue
            if _whole_name(name).search(env_example) or name in settings_fields:
                continue
            undocumented[name] = str(path.relative_to(REPO))

    assert not undocumented, (
        "Environment variables read by GVF but documented nowhere.\n"
        "Add each to .env.example with its default and effect, or make it a "
        "typed setting:\n"
        + "\n".join(
            f"  {name:38s} first read in {path}"
            for name, path in sorted(undocumented.items())
        )
    )


def test_every_documented_env_var_is_read():
    env_example = (REPO / ".env.example").read_text(encoding="utf-8")
    documented = set(ENV_EXAMPLE_ASSIGNMENT.findall(env_example))
    sources = _scanned_sources()
    direct_reads: set[str] = set()
    for path, source in sources.items():
        direct_reads |= _env_reads(ast.parse(source, filename=str(path)))
    settings_fields = _settings_fields()
    settings_path = REPO / "config" / "settings.py"

    def field_used(field: str) -> bool:
        # The field's own declaration is one occurrence; any other use (an
        # attribute read, a getter, a deprecation registry key) is a reader.
        pattern = _whole_name(field)
        hits = sum(len(pattern.findall(source)) for source in sources.values())
        return hits > 1 or not pattern.search(sources[settings_path])

    unread = sorted(
        name
        for name in documented
        if name not in direct_reads
        and not (name in settings_fields and field_used(settings_fields[name]))
    )
    assert not unread, (
        ".env.example documents variables that nothing reads; setting them has "
        "no effect. Remove them, or wire up a reader:\n  " + "\n  ".join(unread)
    )


def test_the_scanner_resolves_indirect_reads():
    tree = ast.parse((REPO / "utils" / "env_utils.py").read_text(encoding="utf-8"))
    assert "GVF_DISABLE_LOCAL_DATA" in _env_reads(tree)


def test_documentation_lookup_matches_whole_names_only():
    text = "# GVF_EZPROXY_HOST=login.example.edu\n"
    assert _whole_name("GVF_EZPROXY_HOST").search(text)
    assert not _whole_name("PROXY_HOST").search(text)
    assert not _whole_name("EZPROXY_HOST").search(text)

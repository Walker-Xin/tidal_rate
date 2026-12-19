"""Read the hash-checked Wolfram tensor and compile its spatial block after AST validation."""
from __future__ import annotations

import ast
import hashlib
import re
from functools import lru_cache
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[3]
TENSOR_PATH = REPO / "inputs" / "Cloc_kerr.wl"
TENSOR_SHA256 = "84aaaa46089158a63bc4cb5b29342883c2bfd1700abb7ef1ebddd5374eeba4b6"

FUNCTIONS = {"Sin": np.sin, "Cos": np.cos, "Sqrt": np.sqrt, "Abs": np.abs}
VARIABLES = ("a", "r", "theta", "dt", "dr", "dtheta", "dphi")
_ALLOWED_NODES = (
    ast.Expression, ast.List, ast.Load, ast.Constant, ast.Name, ast.BinOp,
    ast.UnaryOp, ast.Add, ast.Sub, ast.Mult, ast.Div, ast.Pow, ast.UAdd,
    ast.USub, ast.Call,
)


def sha256(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def parse(source: str) -> ast.Expression:
    """Translate the table's Wolfram text into a validated Python expression tree.

    Raises ``ValueError`` for anything outside the expected data grammar.
    """
    source = re.sub(r"\(\*.*?\*\)", "", source, flags=re.S).strip()
    prefix = "ClocHalt ="
    if not source.startswith(prefix):
        raise ValueError("expected the single assignment 'ClocHalt = ...'")
    source = source[len(prefix):].strip().removesuffix(";").strip()

    tokens = re.findall(r"[A-Za-z][A-Za-z0-9]*|\d+(?:\.\d*)?|\s+|.", source)
    stack, out = [], []
    for token in tokens:
        if token == "[":
            stack.append(")")
            out.append("(")
        elif token == "{":
            stack.append("]")
            out.append("[")
        elif token in ("]", "}"):
            expected = ")" if token == "]" else "]"
            if not stack or stack.pop() != expected:
                raise ValueError("unbalanced Wolfram brackets")
            out.append(expected)
        elif token == "^":
            out.append("**")
        elif token in ("=", ";", ":", "@", "&", "#", "/.", "_", "`", "!"):
            raise ValueError(f"unsupported token {token!r}")
        else:
            out.append(token)
    if stack:
        raise ValueError("unclosed Wolfram bracket")

    try:
        tree = ast.parse("".join(out), mode="eval")
    except SyntaxError as exc:
        raise ValueError(f"table is not an arithmetic expression: {exc}") from None
    for node in ast.walk(tree):
        if not isinstance(node, _ALLOWED_NODES):
            raise ValueError(f"unsupported construct: {type(node).__name__}")
        if isinstance(node, ast.Name) and node.id not in (*VARIABLES, *FUNCTIONS):
            raise ValueError(f"unsupported symbol: {node.id}")
        if isinstance(node, ast.Call) and (
            not isinstance(node.func, ast.Name) or node.func.id not in FUNCTIONS
            or node.keywords or len(node.args) != 1
        ):
            raise ValueError("only one-argument Sin/Cos/Sqrt/Abs calls are allowed")
        if isinstance(node, ast.Constant) and not isinstance(node.value, (int, float)):
            raise ValueError("only numeric constants are allowed")
    body = tree.body
    if not (isinstance(body, ast.List) and len(body.elts) == 4
            and all(isinstance(row, ast.List) and len(row.elts) == 4 for row in body.elts)):
        raise ValueError("expected a 4x4 list")
    return tree


def _compile_cse(entries, filename):
    """Compile a 3x3 nested list of expressions into one function.

    Repeated subexpressions are evaluated once (common-subexpression
    elimination). The table's ~2.8e5 operation nodes reduce to a few thousand
    unique ones. The arithmetic of each unique node is unchanged.
    """
    memo: dict[tuple, str] = {}
    body: list[ast.stmt] = []

    def key(expr):
        if isinstance(expr, ast.Name):
            return ("N", expr.id)
        return ("C", type(expr.value).__name__, repr(expr.value))

    def visit(node):
        if isinstance(node, (ast.Name, ast.Constant)):
            return node
        if isinstance(node, ast.BinOp):
            left, right = visit(node.left), visit(node.right)
            k = ("B", type(node.op).__name__, key(left), key(right))
            new = ast.BinOp(left=left, op=node.op, right=right)
        elif isinstance(node, ast.UnaryOp):
            operand = visit(node.operand)
            if isinstance(node.op, ast.UAdd):
                return operand
            k = ("U", type(node.op).__name__, key(operand))
            new = ast.UnaryOp(op=node.op, operand=operand)
        elif isinstance(node, ast.Call):
            arg = visit(node.args[0])
            k = ("F", node.func.id, key(arg))
            new = ast.Call(func=ast.Name(node.func.id, ctx=ast.Load()), args=[arg], keywords=[])
        else:  # parse() has already rejected everything else
            raise ValueError(f"unexpected node {type(node).__name__}")
        if k not in memo:
            name = f"_t{len(memo)}"
            memo[k] = name
            body.append(ast.Assign(targets=[ast.Name(name, ctx=ast.Store())], value=new))
        return ast.Name(memo[k], ctx=ast.Load())

    result = ast.Tuple(elts=[ast.Tuple(elts=[visit(e) for e in row], ctx=ast.Load())
                             for row in entries], ctx=ast.Load())
    func = ast.FunctionDef(
        name="spatial",
        args=ast.arguments(posonlyargs=[], args=[ast.arg(v) for v in VARIABLES],
                           kwonlyargs=[], kw_defaults=[], defaults=[]),
        body=body + [ast.Return(result)], decorator_list=[], type_params=[])
    module = ast.Module(body=[func], type_ignores=[])
    ast.fix_missing_locations(module)
    namespace = dict(FUNCTIONS)  # names were whitelisted by parse(); nothing else is reachable
    exec(compile(module, filename, "exec"), namespace)
    return namespace["spatial"], len(memo)


class TidalTensor:
    """Evaluator for the spatial block of the tabulated Kerr tidal tensor."""

    def __init__(self, path: Path = TENSOR_PATH, expected_sha256: str | None = TENSOR_SHA256):
        self.path = Path(path)
        self.sha256 = sha256(self.path)
        if expected_sha256 is not None and self.sha256 != expected_sha256:
            raise ValueError(
                f"{self.path} has SHA-256 {self.sha256}, expected {expected_sha256}")
        tree = parse(self.path.read_text())
        entries = [[e for e in row.elts[1:]] for row in tree.body.elts[1:]]
        self._spatial, self.n_operations = _compile_cse(entries, f"{self.path.name}:spatial")

    def spatial(self, a, r, theta, dt, dr, dtheta, dphi) -> np.ndarray:
        """Spatial 3x3 block; array arguments broadcast, giving shape (..., 3, 3)."""
        args = np.broadcast_arrays(*(np.asarray(v, dtype=float)
                                     for v in (a, r, theta, dt, dr, dtheta, dphi)))
        rows = self._spatial(*args)
        shape = args[0].shape
        matrix = np.empty(shape + (3, 3))
        for i in range(3):
            for j in range(3):
                matrix[..., i, j] = rows[i][j]
        return matrix


@lru_cache(maxsize=1)
def default_tensor() -> TidalTensor:
    """The bundled, hash-checked tensor (parsed once per process)."""
    return TidalTensor()

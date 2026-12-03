import ast

import numpy as np
import sympy as sp

MAX_LENGTH = 300
MAX_DEPTH = 24
T = sp.Symbol("t", real=True)
FUNCTIONS = {"sin": sp.sin, "cos": sp.cos, "tan": sp.tan, "exp": sp.exp, "log": sp.log, "sqrt": sp.sqrt,
             "tanh": sp.tanh, "abs": sp.Abs, "min": sp.Min, "max": sp.Max}
CONSTANTS = {"pi": sp.pi, "e": sp.E}
BINARY = {ast.Add: lambda a, b: sp.Add(a, b), ast.Sub: lambda a, b: sp.Add(a, sp.Mul(-1, b)),
          ast.Mult: lambda a, b: sp.Mul(a, b), ast.Div: lambda a, b: sp.Mul(a, sp.Pow(b, -1)),
          ast.Pow: lambda a, b: sp.Pow(a, b)}


class ExpressionError(ValueError):
    pass


def _convert(node, depth):
    if depth > MAX_DEPTH:
        raise ExpressionError(f"expression nesting deeper than {MAX_DEPTH}")
    if isinstance(node, ast.Constant) and type(node.value) in (int, float):
        return sp.Integer(node.value) if isinstance(node.value, int) else sp.Float(node.value)
    if isinstance(node, ast.Name):
        if node.id == "t":
            return T
        if node.id in CONSTANTS:
            return CONSTANTS[node.id]
        raise ExpressionError(f"unknown name {node.id!r}; only 't' and {sorted(CONSTANTS)} are allowed")
    if isinstance(node, ast.BinOp) and type(node.op) in BINARY:
        return BINARY[type(node.op)](_convert(node.left, depth + 1), _convert(node.right, depth + 1))
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.USub, ast.UAdd)):
        v = _convert(node.operand, depth + 1)
        return sp.Mul(-1, v) if isinstance(node.op, ast.USub) else v
    if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id in FUNCTIONS and not node.keywords:
        if not node.args:
            raise ExpressionError(f"{node.func.id}() needs arguments")
        return FUNCTIONS[node.func.id](*(_convert(a, depth + 1) for a in node.args))
    if isinstance(node, ast.Call) and isinstance(node.func, ast.Constant):
        raise ExpressionError(f"'{ast.unparse(node)}' reads a number as a function; write multiplication explicitly, e.g. "
                              f"'{ast.unparse(node.func)}*({', '.join(ast.unparse(a) for a in node.args)})'")
    if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id in FUNCTIONS:
        raise ExpressionError(f"{node.func.id}() takes positional arguments only")
    if isinstance(node, ast.Call):
        name = ast.unparse(node.func)
        raise ExpressionError(f"function '{name}' is not allowed; use one of {sorted(FUNCTIONS)}")
    raise ExpressionError(f"disallowed syntax {type(node).__name__} in expression")


def parse_expression(text):
    if not isinstance(text, str):
        raise ExpressionError("expression must be a string")
    if len(text) > MAX_LENGTH:
        raise ExpressionError(f"expression longer than {MAX_LENGTH} characters")
    try:
        tree = ast.parse(text, mode="eval")
    except SyntaxError as e:
        raise ExpressionError(f"cannot parse expression: {e.msg}") from None
    expr = _convert(tree.body, 0)
    if expr.free_symbols - {T}:
        raise ExpressionError("expression may only depend on t")
    return expr


def compile_expression(text):
    expr = parse_expression(text)
    fn = sp.lambdify(T, expr, modules="numpy")
    return lambda t: np.broadcast_to(np.asarray(fn(np.asarray(t, float)), float), np.shape(t)).astype(float)

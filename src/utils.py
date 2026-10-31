import sage
from sage.all import Matrix, lcm, QQ, SR
from sage.arith.misc import gcd
import math
from functools import reduce
import re
from pydantic import BaseModel
from typing import Callable


def is_float(s):
    try:
        float(s)
        return True
    except (ValueError, TypeError):
        return False


def strip_abs_str(expr):
    return SR(str(expr)[4:-1])


def integer_nullspace(M) -> list:
    """Integer basis for right kernel"""
    M_qq = Matrix(QQ, M)
    K = M_qq.right_kernel()
    result = []
    for vec in K.basis():
        L = lcm([v.denominator() for v in vec])
        int_vec = [int(v * L) for v in vec]

        g = gcd(int_vec)
        if g != 0:
            int_vec = [x // g for x in int_vec]

        result.append(int_vec)
    return result


def get_addends(expr):
    """
    Разбивает символьное выражение на список отдельных слагаемых (со знаками).
    """
    expr_expanded = SR(expr).expand()

    if expr_expanded.operator() is sage.symbolic.operators.add_vararg:
        return list(expr_expanded.operands())
    else:
        return [expr_expanded]


def find_gcd(numbers):
    return reduce(math.gcd, numbers)


def split_equations(text):
    """Разбивает большой текст по меткам '(N)' в начале строки."""
    parts = re.split(r"\n\(\d+\)\n", "\n" + text.strip() + "\n")
    return [p.strip() for p in parts if p.strip()]


class VarietyConfig(BaseModel):
    conditions: list[Callable]
    name: str
    compute_3_eqiations: bool = True
    compute_4_eqiations: bool = True

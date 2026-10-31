import sage
from sage.all import QQ, SR, Algebras, PolynomialRing
from sage.structure.element import Element
from sage.structure.parent import Parent
from sage.symbolic.function import BuiltinFunction
from sage.symbolic.expression import Expression
from sage.symbolic.expression_conversions import ExpressionTreeWalker


class LinearMu(BuiltinFunction):
    def __init__(self, name: str):
        BuiltinFunction.__init__(self, name, nargs=2)

    def _eval_(self, u, v):
        if isinstance(u, Expression):
            operator = u.operator()
            if operator is sage.symbolic.operators.add_vararg:
                return sum(self(arg, v) for arg in u.operands())
            elif operator is sage.symbolic.operators.mul_vararg:
                coeff = QQ(1)
                rest = SR(1)
                for arg in u.operands():
                    if arg in QQ:
                        coeff *= QQ(arg)
                    else:
                        rest *= arg
                if coeff != 1:
                    return coeff * self(rest, v)

        if isinstance(v, Expression):
            operator = v.operator()
            if operator is sage.symbolic.operators.add_vararg:
                return sum(self(u, arg) for arg in v.operands())
            elif operator is sage.symbolic.operators.mul_vararg:
                coeff = QQ(1)
                rest = SR(1)
                for arg in v.operands():
                    if arg in QQ:
                        coeff *= QQ(arg)
                    else:
                        rest *= arg
                if coeff != 1:
                    return coeff * self(u, rest)

        return None


mu_1 = LinearMu(name="mu_1")
mu_2 = LinearMu(name="mu_2")
mu_3 = LinearMu(name="mu_3")

R_base = PolynomialRing(
    QQ,
    names=(
        "x_0",
        "x_1",
        "x_2",
        "x_3",
        "y_0",
        "y_1",
        "y_2",
        "y_3",
        "z_0",
        "z_1",
        "z_2",
        "z_3",
        "w_0",
        "w_1",
        "w_2",
        "w_3",
    ),
)


class CustomTupleElement(Element):
    def __init__(self, parent, value):
        self.value = tuple(value)
        Element.__init__(self, parent)

    def _repr_(self):
        return f"Element{self.value}"

    def __getitem__(self, key):
        return self.value[key]

    def _add_(self, other):
        return self.parent()(
            (
                self.value[0] + other.value[0],
                self.value[1] + other.value[1],
                self.value[2] + other.value[2],
                self.value[3] + other.value[3],
            )
        )

    def _sub_(self, other):
        return self.parent()(
            (
                self.value[0] - other.value[0],
                self.value[1] - other.value[1],
                self.value[2] - other.value[2],
                self.value[3] - other.value[3],
            )
        )

    def _mul_(self, other):
        u0, u1, u2, u3 = self.value
        v0, v1, v2, v3 = other.value

        w0 = u0 * v0
        w1 = mu_1(u0, v0) + u1 * v0 + u0 * v1
        w2 = mu_2(u0, v0) + mu_1(u0, v1) + mu_1(u1, v0) + u1 * v1 + u0 * v2 + u2 * v0
        w3 = (
            mu_3(u0, v0)
            + mu_2(u1, v0)
            + mu_2(u0, v1)
            + mu_1(u2, v0)
            + mu_1(u1, v1)
            + mu_1(u0, v2)
            + u2 * v1
            + u1 * v2
            + u3 * v0
            + u0 * v3
        )

        return self.parent()(
            (SR(w0).expand(), SR(w1).expand(), SR(w2).expand(), SR(w3).expand())
        )

    def __eq__(self, other):
        if not isinstance(other, CustomTupleElement):
            return False
        return all(
            SR(a).expand() == SR(b).expand() for a, b in zip(self.value, other.value)
        )

    def __abs__(self):
        u0, u1, u2, u3 = self.value
        return self.parent()(
            (
                SR(abs(u0)).expand(),
                SR(abs(u1)).expand(),
                SR(abs(u2)).expand(),
                SR(abs(u3)).expand(),
            )
        )

    def __neg__(self):
        u0, u1, u2, u3 = self.value
        return self.parent()(
            (
                SR(-(u0)).expand(),
                SR(-(u1)).expand(),
                SR(-(u2)).expand(),
                SR(-(u3)).expand(),
            )
        )


class CustomTupleAlgebra(Parent):
    def __init__(self):
        Parent.__init__(self, category=Algebras(SR))

    def _element_constructor_(self, value):
        return CustomTupleElement(self, value)


class AdvancedBracketConverter(ExpressionTreeWalker):
    def __init__(self, target_function):
        self.target = target_function
        ExpressionTreeWalker.__init__(self, SR)

    def __call__(self, expr):
        if not isinstance(expr, sage.symbolic.expression.Expression):
            return str(expr)

        op = expr.operator()
        if op is None:
            return str(expr)

        if op is sage.symbolic.operators.mul_vararg:
            operands = expr.operands()
            has_minus = False
            clean_ops = []

            for o in operands:
                if o in QQ and o < 0:
                    has_minus = True
                    if o != -1:
                        clean_ops.append(self(abs(o)))
                else:
                    clean_ops.append(self(o))

            res_str = "*".join(clean_ops)
            return f"-{res_str}" if has_minus else res_str

        args = [self(arg) for arg in expr.operands()]

        if op == self.target:
            return f"[{args[0]}, {args[1]}]"

        if op is sage.symbolic.operators.add_vararg:
            return " + ".join(args).replace("+ -", "- ")

        return f"{op}({', '.join(args)})"

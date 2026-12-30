from copy import deepcopy
from itertools import combinations, permutations, product
from src.asscom_environment import R_base, CustomTupleAlgebra, CustomTupleElement

from src.framework import IdentitySystemProcessor
from src.groups_sym import make_group_S4_S4_plus_swap
from src.symmetrizers import independent_equations_sparse
from src.utils import split_equations
from src.tex_wrappers import TexRepresentationResult

x0, x1, x2, x3, y0, y1, y2, y3, z0, z1, z2, z3, w0, w1, w2, w3 = R_base.gens()

A = CustomTupleAlgebra()

X = A((x0, x1, x2, x3))
Y = A((y0, y1, y2, y3))
Z = A((z0, z1, z2, z3))
W = A((w0, w1, w2, w3))


class CalculationPipeline:
    def __init__(self, variety_config: dict):
        self.variety_config = variety_config

    def compute_4_arity_equations(self) -> dict[int, str]:
        identity_system_deg_4: dict[str, CustomTupleElement] = {}

        S_0 = list(
            map(
                lambda t: [*t[0], t[1]],
                product(
                    list(combinations([X, Y, Z, W], 2)),
                    [x[0] * x[1] for x in list(combinations([X, Y, Z, W], 2))],
                ),
            )
        )

        S_1 = [[a, c, b] for a, b, c in S_0]

        S_2 = [[c, a, b] for a, b, c in S_0]

        S = S_0 + S_1 + S_2

        for t in S:
            t_0, t_1, t_2 = t[0], t[1], t[2]

            for condition_predicate in self.variety_config["conditions"]:
                current_n = len(identity_system_deg_4)
                identity_system_deg_4[
                    f"{self.variety_config['name']}Deg4_{current_n}"
                ] = condition_predicate(t_0, t_1, t_2)

        result = {}
        for deg in [1, 2, 3]:
            instance_d_4 = IdentitySystemProcessor(deepcopy(identity_system_deg_4), deg)
            result[deg] = TexRepresentationResult(instance_d_4).show_result(
                return_text=True, return_sympy=True
            )

        return result

    def compute_3_arity_equations(self) -> dict[int, str]:
        identity_system_deg_3: dict[str, CustomTupleElement] = {}

        S = list(permutations([X, Y, Z], 3))

        for t in S:
            t_0, t_1, t_2 = t[0], t[1], t[2]

            for condition_predicate in self.variety_config["conditions"]:
                current_n = len(identity_system_deg_3)
                identity_system_deg_3[
                    f"{self.variety_config['name']}Deg3_{current_n}"
                ] = condition_predicate(t_0, t_1, t_2)

        result = {}
        for deg in [1, 2]:
            instance_d_3 = IdentitySystemProcessor(deepcopy(identity_system_deg_3), deg)
            result[deg] = TexRepresentationResult(instance_d_3).show_result(
                return_text=True, return_sympy=True
            )

        return result

    def get_result(self) -> str:
        equations_h_3 = self.compute_3_arity_equations()
        equations_h_4 = self.compute_4_arity_equations()

        result_equations = ""
        G_big = make_group_S4_S4_plus_swap()

        result_equations += "3-equations:\n"
        for deg, eq_text in equations_h_3.items():
            eqs = split_equations(eq_text)

            indep2 = independent_equations_sparse(eqs, G_big)

            parsed_eqs = split_equations(eq_text)

            cleared_eqs = []
            for i, eq in enumerate(parsed_eqs):
                if i in indep2:
                    cleared_eqs.append(eq)

            assert len(cleared_eqs) == len(indep2)

            result_equations += f"Coefficient at h^{deg}:\n"
            result_equations += "\n\n".join(cleared_eqs)

        result_equations += "4-equations:\n"
        for deg, eq_text in equations_h_4.items():
            eqs = split_equations(eq_text)

            indep2 = independent_equations_sparse(eqs, G_big)

            parsed_eqs = split_equations(eq_text)

            cleared_eqs = []
            for i, eq in enumerate(parsed_eqs):
                if i in indep2:
                    cleared_eqs.append(eq)

            assert len(cleared_eqs) == len(indep2)

            result_equations += f"Coefficient at h^{deg}:\n"
            result_equations += "\n\n".join(cleared_eqs)

        return result_equations

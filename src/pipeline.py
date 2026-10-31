from typing import Iterable

import pandas as pd
from tqdm import tqdm
from itertools import combinations, permutations, product
import matplotlib.pyplot as plt

from src.asscom_environment import R_base, CustomTupleAlgebra, CustomTupleElement
from src.framework import IdentitySystemProcessor
from src.groups_sym import (
    SymmetryGroup,
)
from src.symmetrizers import independent_equations_sparse
from src.utils import split_equations, VarietyConfig
from src.tex_wrappers import TexRepresentationResult

x0, x1, x2, x3, y0, y1, y2, y3, z0, z1, z2, z3, w0, w1, w2, w3 = R_base.gens()

A = CustomTupleAlgebra()

X = A((x0, x1, x2, x3))
Y = A((y0, y1, y2, y3))
Z = A((z0, z1, z2, z3))
W = A((w0, w1, w2, w3))


def arity_4_instances() -> list[list[CustomTupleElement]]:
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

    return S_0 + S_1 + S_2


class CalculationPipeline:
    def __init__(self, variety_config: VarietyConfig):
        self.variety_config = variety_config

    def compute_n_arity_equations(self, arity: int) -> dict[int, str]:
        identity_system_deg_n: dict[str, CustomTupleElement] = {}

        match arity:
            case 4:
                S = arity_4_instances()
            case 3:
                S = list(permutations([X, Y, Z], 3))  # type: ignore
            case _:
                raise ValueError(f"Wrong arity: {arity}")
        used_predicates_cache_: list[Iterable] = []
        for t in tqdm(S, desc="combinations"):
            t_0, t_1, t_2 = t[0], t[1], t[2]

            for condition_predicate in self.variety_config.conditions:
                current_n = len(identity_system_deg_n)
                current_predicate = condition_predicate(t_0, t_1, t_2)
                if all(
                    any(abs(a_) != abs(b_) for a_, b_ in zip(current_predicate, p_))
                    for p_ in used_predicates_cache_
                ):

                    used_predicates_cache_.append(current_predicate)
                    identity_system_deg_n[
                        f"{self.variety_config.name}Deg{arity}_{current_n}"
                    ] = current_predicate

        result = {}
        for deg in tqdm(list(range(1, arity)), desc="degs"):
            instance_d_n = IdentitySystemProcessor(identity_system_deg_n, deg)
            result[deg] = TexRepresentationResult(instance_d_n).show_result(
                return_text=True, return_sympy=True
            )

        return result

    def compute_4_arity_equations(self) -> dict[int, str]:
        identity_system_deg_4: dict[str, CustomTupleElement] = {}

        S = arity_4_instances()

        used_predicates_cache_: list[Iterable] = []
        for t in tqdm(S, desc="combinations"):
            t_0, t_1, t_2 = t[0], t[1], t[2]

            for condition_predicate in self.variety_config.conditions:
                current_n = len(identity_system_deg_4)
                current_predicate = condition_predicate(t_0, t_1, t_2)
                if all(
                    any(abs(a_) != abs(b_) for a_, b_ in zip(current_predicate, p_))
                    for p_ in used_predicates_cache_
                ):

                    used_predicates_cache_.append(current_predicate)
                    identity_system_deg_4[
                        f"{self.variety_config.name}Deg4_{current_n}"
                    ] = current_predicate

        result = {}
        for deg in tqdm([1, 2, 3], desc="degs"):
            instance_d_4 = IdentitySystemProcessor(identity_system_deg_4, deg)
            result[deg] = TexRepresentationResult(instance_d_4).show_result(
                return_text=True, return_sympy=True
            )

        return result

    def compute_3_arity_equations(self) -> dict[int, str]:
        identity_system_deg_3: dict[str, CustomTupleElement] = {}

        S = list(permutations([X, Y, Z], 3))
        used_predicates_cache_: list[Iterable] = []
        for t in tqdm(S, desc="combinations"):
            t_0, t_1, t_2 = t[0], t[1], t[2]

            for condition_predicate in self.variety_config.conditions:
                current_n = len(identity_system_deg_3)
                current_predicate = condition_predicate(t_0, t_1, t_2)
                if all(
                    any(abs(a_) != abs(b_) for a_, b_ in zip(current_predicate, p_))
                    for p_ in used_predicates_cache_
                ):
                    used_predicates_cache_.append(current_predicate)

                    identity_system_deg_3[
                        f"{self.variety_config.name}Deg3_{current_n}"
                    ] = current_predicate

        result = {}
        for deg in tqdm([1, 2], desc="degs"):
            instance_d_3 = IdentitySystemProcessor(identity_system_deg_3, deg)
            result[deg] = TexRepresentationResult(instance_d_3).show_result(
                return_text=True, return_sympy=True
            )

        return result

    def get_result(self) -> str:
        equations: dict = {}

        for arity in [3, 4]:
            if getattr(self.variety_config, f"compute_{arity}_eqiations", False):
                print(f"Computing {arity}-equations...")
                equations[arity] = self.compute_n_arity_equations(arity)
                # match arity:
                #     case 3:
                #         equations_h_3 = self.compute_n_arity_equations(arity)
                #     case 4:
                #         equations_h_4 = self.compute_n_arity_equations(arity)
                print(f"{arity}-equations computed.")

        result_equations = ""
        # S4_sim = make_group_S4_simultaneous()
        # S4_S4 = make_group_S4_S4()
        # S4_S4_Z2 = make_group_S4_S4_plus_swap()

        for arity in [3, 4]:
            Sn_sym = SymmetryGroup(arity=arity, symmetry_type="S_n").get_group()
            Sn_Sn_sym = SymmetryGroup(
                arity=arity, symmetry_type="S_n x S_n"
            ).get_group()
            Sn_Sn_Lm_sym = SymmetryGroup(
                arity=arity, symmetry_type="S_n x S_n x Z_m"
            ).get_group()
            result_equations += f"\n\n{arity}-equations:"
            if arity not in equations.keys():
                continue
            print(f"Finding symmetries in {arity}-equations...")
            for deg, eq_text in equations[arity].items():
                print(f"deg = {deg}")
                result_equations += f"\n\nCoefficient at h^{deg}:\n"

                stats_symm = {}
                cleared_eqs, stats_1 = self.get_symmetries_factorization(
                    eq_text, Sn_sym
                )
                cleared_eqs, stats_2 = self.get_symmetries_factorization(
                    cleared_eqs, Sn_Sn_sym
                )
                cleared_eqs, stats_3 = self.get_symmetries_factorization(
                    cleared_eqs, Sn_Sn_Lm_sym
                )

                stats_symm["no sym"] = stats_1["start_len"]
                stats_symm[f"S_{arity}"] = stats_1["fin_len"]
                stats_symm[f"S_{arity} x S_{arity}"] = stats_2["fin_len"]
                stats_symm[f"S_{arity} x S_{arity} x Z_2"] = stats_3["fin_len"]

                pd.DataFrame(
                    {"n equations": stats_symm.values()},
                    index=stats_symm.keys(),
                    dtype=int,
                ).plot(kind="bar", figsize=(4, 2), width=1)
                plt.show()

                result_equations += cleared_eqs

        # result_equations += "\n\n3-equations:"
        # print("Finding symmetries in 3-equations...")
        # for deg, eq_text in equations_h_3.items():
        #     print(f"deg = {deg}")
        #     result_equations += f"\n\nCoefficient at h^{deg}:\n"

        #     stats_symm = {}
        #     cleared_eqs, stats_1 = self.get_symmetries_factorization(eq_text, S4_sim)
        #     cleared_eqs, stats_2 = self.get_symmetries_factorization(cleared_eqs, S4_S4)
        #     cleared_eqs, stats_3 = self.get_symmetries_factorization(cleared_eqs, S4_S4_Z2)

        #     stats_symm["no sym"] = stats_1["start_len"]
        #     stats_symm["S_3"] = stats_1["fin_len"]
        #     stats_symm["S_3 x S_3"] = stats_2["fin_len"]
        #     stats_symm["S_3 x S_3 x Z_2"] = stats_3["fin_len"]

        #     pd.DataFrame(
        #         {"n equations": stats_symm.values()},
        #         index=stats_symm.keys(),
        #         dtype=int,
        #     ).plot(kind='bar', figsize=(4,2), width=1)
        #     plt.show()

        #     result_equations += cleared_eqs

        # result_equations += "\n\n4-equations:"
        # print("Finding symmetries in 4-equations...")
        # for deg, eq_text in equations_h_4.items():
        #     print(f"deg = {deg}")
        #     result_equations += f"\n\nCoefficient at h^{deg}:\n"

        #     stats_symm = {}
        #     cleared_eqs, stats_1 = self.get_symmetries_factorization(eq_text, S4_sim)
        #     cleared_eqs, stats_2 = self.get_symmetries_factorization(cleared_eqs, S4_S4)
        #     cleared_eqs, stats_3 = self.get_symmetries_factorization(cleared_eqs, S4_S4_Z2)

        #     stats_symm["no sym"] = stats_1["start_len"]
        #     stats_symm["S_4"] = stats_1["fin_len"]
        #     stats_symm["S_4 x S_4"] = stats_2["fin_len"]
        #     stats_symm["S_4 x S_4 x Z_2"] = stats_3["fin_len"]

        #     pd.DataFrame(
        #         {"n equations": stats_symm.values()},
        #         index=stats_symm.keys(),
        #         dtype=int,
        #     ).plot(kind='bar', figsize=(4,2), width=1)
        #     plt.show()

        #     result_equations += cleared_eqs

        return result_equations

    def get_symmetries_factorization(self, eq_text: str, group) -> tuple[str, dict]:
        eqs = split_equations(eq_text)

        indep2 = independent_equations_sparse(eqs, group, verbose=False)

        parsed_eqs = split_equations(eq_text)
        stats = {}

        stats["start_len"] = len(parsed_eqs)

        cleared_eqs = []
        for i, eq in enumerate(parsed_eqs):
            if i in indep2:
                cleared_eqs.append(eq)

        assert len(cleared_eqs) == len(indep2)

        res = "\n\n".join(cleared_eqs)

        res = ""

        stats["fin_len"] = len(cleared_eqs)
        for n, cleared_eq in enumerate(cleared_eqs):
            res += f"({n})\n{cleared_eq}\n"

        return res, stats

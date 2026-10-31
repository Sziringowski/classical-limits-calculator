import numpy as np
from itertools import product


from sage.all import SR

from tqdm import tqdm

from src.utils import get_addends, integer_nullspace, is_float


class IdentitySystemProcessor:
    def __init__(self, identity_system: dict, deg: int):
        self.identity_system = identity_system
        self.deg = deg

        self.high_order_mapping: dict = {k: {} for k in range(2, deg + 1)}
        self.first_order_mapping: dict = {k: {} for k in range(1, deg + 1)}
        self.betas_mappping: dict = {k: {} for k in range(1, deg + 1)}
        self.betas: dict[int, dict] = {}

        print("Forming A(1,k) mappings...")
        self.form_a_1_2_mapping()
        print(f"A(1,k) formed with count: {len(self.first_order_mapping)}")
        print("Forming beta mappings...")
        self.form_betas()
        print("Betas formed")

    @staticmethod
    def strip_abs_str(expr):
        expr_str = str(expr)
        par_l = expr_str.split("(")
        expr_str = "(".join(par_l[1:])
        par_r = expr_str.split(")")
        expr_str = ")".join(par_r[:-2] + [par_r[-1]])

        if "abs" in str(expr):
            try:
                return SR(expr_str)
            except TypeError as e:
                print("Orig expr:", expr)
                raise TypeError(e)
        return expr

    @staticmethod
    def obtain_expression_sign(expr) -> int:
        fe = str(expr)[0]
        if fe == "-":
            return -1
        return 1

    def collect_mu_args(self, expr, target="mu_1") -> list[list]:
        """
        Возвращает список аргументов всех вызовов target(...) в expr.
        Каждый элемент --- кортеж аргументов соответствующего вызова.
        """
        assert not isinstance(expr, str), "!!!"
        result = []

        def rec(e):
            if not hasattr(e, "operator"):
                return
            op = e.operator()
            if op is None:
                return
            if str(op) == target:
                result.append(e.operands())
            for a in e.operands():
                rec(a)

        rec(expr)
        return result

    def _remove_leading_num_coef(
        self, e1: str, return_coef: bool = False
    ) -> str | tuple[float, str]:
        splitted_e1 = e1.split("*")
        if not return_coef:
            if is_float(splitted_e1[0]):
                return "*".join(splitted_e1[1:])
            return e1
        else:
            if is_float(splitted_e1[0]):
                return float(splitted_e1[0]), "*".join(splitted_e1[1:])
            return 1, e1

    def _get_h_n_coef(self) -> dict:
        return {k: v[self.deg] for k, v in self.identity_system.items()}

    def forms_betas_list(self, original: list[list]) -> list[list]:
        res = []

        for sigma in product(*[[0, 1] for _ in range(len(original))]):
            item_permutated = original.copy()

            for i, s in enumerate(sigma):
                if s == 1:
                    item_permutated[i] = item_permutated[i][::-1]

            res.append(item_permutated)

        return res

    def get_flatten_coef_distinct(self) -> set[str]:
        raw_values = self._get_h_n_coef().values()
        flatten_coeffs: list[str] = []
        for v in raw_values:
            addends = get_addends(v)
            flatten_coeffs.extend(
                list(map(lambda t: self._remove_leading_num_coef(str(abs(t))), addends))  # type: ignore
            )

        return set(flatten_coeffs)

    def form_a_1_2_mapping(self) -> None:
        flatten_coefs: set[str] = self.get_flatten_coef_distinct()
        coefs_ho = set()
        for coef in flatten_coefs:
            if coef.count("mu_2") >= 1:
                self.high_order_mapping[2][coef] = len(self.high_order_mapping[2])
                coefs_ho.add(coef)

            elif coef.count("mu_3") >= 1:
                self.high_order_mapping[3][coef] = len(self.high_order_mapping[3])
                coefs_ho.add(coef)

        coefs_fo = flatten_coefs - coefs_ho

        for coef in coefs_fo:
            for n in range(1, self.deg + 1):
                if coef.count("mu_1") == n:
                    self.first_order_mapping[n][coef] = len(self.first_order_mapping[n])

    def forms_linear_system(self) -> tuple[dict, dict]:
        raw_values = self._get_h_n_coef()

        n_equations = len(raw_values)
        matrices_high_order = {}

        for order in self.high_order_mapping.keys():
            if len(self.high_order_mapping[order].values()) > 0:
                d_current_order = max(self.high_order_mapping[order].values()) + 1
                matrices_high_order[order] = np.zeros((n_equations, d_current_order))

        matrices_first_order = {}

        for order in self.first_order_mapping.keys():
            if len(self.first_order_mapping[order].values()) > 0:
                d_current_order = max(self.first_order_mapping[order].values()) + 1
                matrices_first_order[order] = np.zeros((n_equations, d_current_order))

        for i, v in enumerate(raw_values.values()):
            addends = get_addends(v)
            for a_ in addends:
                c, x = self._remove_leading_num_coef(str(a_), return_coef=True)  # type: ignore
                sg = self.obtain_expression_sign(str(a_))
                abs_x = f"abs({x})" if sg == 1 else f"abs({x[1:]})"

                for order in self.high_order_mapping.keys():
                    if abs_x in self.high_order_mapping[order].keys():
                        matrices_high_order[order][
                            i, self.high_order_mapping[order][abs_x]
                        ] = (c * sg)

                for order in self.first_order_mapping.keys():
                    if abs_x in self.first_order_mapping[order].keys():
                        matrices_first_order[order][
                            i, self.first_order_mapping[order][abs_x]
                        ] = (c * sg)

        return matrices_first_order, matrices_high_order

    # def form_betas(self):

    #     # matrices_first_order, _ = self.forms_linear_system()

    #     betas = {k: {} for k in range(1, self.deg + 1)}
    #     self.non_match_indeces = {k: [] for k in range(1, self.deg + 1)}

    #     for n in tqdm(list(range(1, self.deg + 1)), desc="degree [betas]"):
    #         # p_1_n_indexes = []

    #         original = self.forms_betas_list(
    #             self.collect_mu_args(
    #                 self.strip_abs_str(
    #                     self._remove_leading_num_coef(
    #                         list(self.first_order_mapping[n].keys())[0]
    #                     )
    #                 )
    #             )
    #         )

    #         values_n_args = []
    #         values_n_args_flatten = []
    #         saved_coefs = []

    #         for coef in self.first_order_mapping[n].keys():
    #             beta = self.forms_betas_list(
    #                 self.collect_mu_args(
    #                     self.strip_abs_str(self._remove_leading_num_coef(coef))
    #                 )
    #             )

    #             beta_flatten = []
    #             for b0 in beta:
    #                 for b in b0:
    #                     beta_flatten.append(list(map(str, b)))

    #             if sorted(beta_flatten) not in values_n_args_flatten:
    #                 values_n_args.append(beta)
    #                 values_n_args_flatten.append(sorted(beta_flatten))
    #                 saved_coefs.append(coef)

    #         self.betas_mappping[n] = saved_coefs

    #         betas[n] = []

    #         for number_of_coef, coef in tqdm(
    #             enumerate(self.first_order_mapping[n].keys()), colour="blue"
    #         ):
    #             coef_beta_signature = self.collect_mu_args(
    #                 self.strip_abs_str(self._remove_leading_num_coef(coef))
    #             )

    #             for i, beta in enumerate(values_n_args):
    #                 for j, beta_i_signature in enumerate(beta):
    #                     try:
    #                         if sorted(beta_i_signature, key=str) == sorted(
    #                             coef_beta_signature, key=str
    #                         ):

    #                             sg = (
    #                                 1
    #                                 if sum(
    #                                     list(
    #                                         product(
    #                                             *[[0, 1] for _ in range(len(original))]
    #                                         )
    #                                     )[j]
    #                                 )
    #                                 % 2
    #                                 == 0
    #                                 else -1
    #                             )
    #                             betas[n].append([i, number_of_coef, sg])
    #                     except Exception as e:
    #                         print(beta_i_signature)
    #                         print(coef_beta_signature)
    #                         raise Exception(e)

    #                 beta_0 = self.forms_betas_list(
    #                     self.collect_mu_args(
    #                         self.strip_abs_str(self._remove_leading_num_coef(coef))
    #                     )
    #                 )

    #         for i, beta_0 in enumerate(values_n_args):
    #             if len(beta_0) != len(list(filter(lambda b_0: b_0[0] == i, betas[n]))):
    #                 self.non_match_indeces[n].append(i)
    #         self.non_match_indeces[n] = list(set(self.non_match_indeces[n]))

    #     self.betas = betas

    def form_betas(self):
        from collections import Counter

        betas = {k: {} for k in range(1, self.deg + 1)}
        self.non_match_indeces = {k: [] for k in range(1, self.deg + 1)}

        for n in tqdm(range(1, self.deg + 1), desc="degree [betas]"):
            coefs_list = list(self.first_order_mapping[n].keys())
            if not coefs_list:
                continue

            coef_sigs = [
                self.collect_mu_args(
                    self.strip_abs_str(self._remove_leading_num_coef(c))
                )
                for c in coefs_list
            ]

            coef_keys = [tuple(sorted(str(x) for x in s)) for s in coef_sigs]

            values_n_args = []
            values_n_args_set = set()
            saved_coefs = []

            for coef, s in zip(coefs_list, coef_sigs):
                beta = self.forms_betas_list(s)
                beta_flatten_key = tuple(sorted(str(b) for b0 in beta for b in b0))
                if beta_flatten_key not in values_n_args_set:
                    values_n_args_set.add(beta_flatten_key)
                    values_n_args.append(beta)
                    saved_coefs.append(coef)

            self.betas_mappping[n] = saved_coefs
            betas[n] = []

            key_to_ij = {}
            for i, beta in enumerate(values_n_args):
                for j, beta_i_sig in enumerate(beta):
                    k = tuple(sorted(str(x) for x in beta_i_sig))
                    key_to_ij.setdefault(k, []).append((i, j))

            max_j = max((len(beta) for beta in values_n_args), default=0)
            parity = [1 if bin(j).count("1") % 2 == 0 else -1 for j in range(max_j)]

            for number_of_coef, coef_key in enumerate(coef_keys):
                for i, j in key_to_ij.get(coef_key, ()):
                    betas[n].append(
                        [i, number_of_coef, parity[j]]
                    )  # ← список, не кортеж

            counts = Counter(entry[0] for entry in betas[n])
            for i, beta_0 in enumerate(values_n_args):
                if len(beta_0) != counts.get(i, 0):
                    self.non_match_indeces[n].append(i)

        self.betas = betas

    def forms_beta_transform_matrices(self) -> dict:
        b_matrix_transformation_orders = {}

        self.left_kernels: dict[int, list] = {k: [] for k in range(1, self.deg + 1)}

        for order, v in self.betas.items():
            shape_current = (max(t[0] for t in v) + 1, max(t[1] for t in v) + 1)

            b_matrix_transformation_orders[order] = np.zeros(shape_current)

            for t in v:
                b_matrix_transformation_orders[order][t[0], t[1]] = t[2]

        return b_matrix_transformation_orders

    def find_left_kernels_for_high_orders(self) -> list:
        high_order_matrices = self.forms_linear_system()[1]

        all_high_order_matrices = list(high_order_matrices.values())
        if len(all_high_order_matrices) == 0:
            return []

        merged_high_order_matrices = np.hstack(all_high_order_matrices)

        left_kernel = integer_nullspace(merged_high_order_matrices.T)

        return left_kernel

    def result_system(self) -> dict:
        b_matrix_transformation_orders = self.forms_beta_transform_matrices()
        left_kernel = self.find_left_kernels_for_high_orders()

        result_matrices = {}
        for order in range(1, self.deg + 1):
            if left_kernel:
                m = (
                    left_kernel
                    @ self.forms_linear_system()[0][order]
                    @ b_matrix_transformation_orders[order].T
                )
            else:
                m = (
                    self.forms_linear_system()[0][order]
                    @ b_matrix_transformation_orders[order].T
                )

            left_kernel_beta = np.array(
                integer_nullspace(m[:, self.non_match_indeces[order]].T)
            )
            if sum(left_kernel_beta.shape) > 0:
                m = left_kernel_beta @ m
            result_matrices[order] = m

        return result_matrices

from tqdm import tqdm
from sage.all import QQ, lcm, Matrix
from src.framework import IdentitySystemProcessor


class TexRepresentationResult:
    def __init__(self, processor: IdentitySystemProcessor):
        self.processor = processor

    @staticmethod
    def independent_rows_sympy(M):
        """
        M: sympy.Matrix или список списков.
        Возвращает матрицу из линейно независимых строк (базис строк).
        """
        M = Matrix(QQ, M)
        basis = M.row_space().basis_matrix()
        return basis

    @staticmethod
    def double_brackets(expr_str: str, target_name="mu_1") -> str:

        res = expr_str.replace("(", "[").replace(")", "]").replace(target_name, "")

        return res

    def show_result(self, return_text: bool = False, return_sympy: bool = False) -> str:
        print("system matrix computation...")
        rs = self.processor.result_system()
        print("system matrix computation fin")
        result_text = ""

        for d, m in tqdm(rs.items(), desc="system iteration"):
            if not return_text:
                m_ind_rows = self.independent_rows_sympy(m)
            else:
                m_ind_rows = self.independent_rows_sympy(m)

            print(f"rank of system with degree {d}: {m_ind_rows.rank()}")

            for i in tqdm(list(range(m_ind_rows.nrows())), colour="green"):
                coefficients = [
                    c_
                    for c_, _ in zip(
                        m_ind_rows[i],
                        list(
                            map(
                                lambda s: self.double_brackets(s[4:-1]),
                                self.processor.betas_mappping[d],
                            )
                        ),
                    )
                    if abs(c_) > 0
                ]
                if len(coefficients) == 0:
                    continue

                L = lcm([c.denominator() for c in coefficients])

                res_text = "+".join(
                    [
                        f"{c_ * L}{e_}"
                        for c_, e_ in zip(
                            m_ind_rows[i],
                            list(
                                map(
                                    lambda s: self.double_brackets(s[4:-1]),
                                    self.processor.betas_mappping[d],
                                )
                            ),
                        )
                        if abs(c_) > 0
                    ]
                )
                if return_sympy:
                    res_text = res_text.replace("+-", " - ")
                else:
                    res_text = (
                        res_text.replace("+-", " - ")
                        .replace("*", r"\cdot ")
                        .replace("+", " + ")
                    )
                if not return_text:
                    print(f"({i})\n{res_text}")
                else:
                    result_text += f"({i})\n{res_text}" + "\n"
        return result_text


def compute(identity_system, details: bool = False):
    for d in [1, 2, 3]:
        print("Order:", d)
        try:
            if details:
                print(
                    TexRepresentationResult(
                        IdentitySystemProcessor(identity_system, d)
                    ).processor.result_system()
                )
            else:
                TexRepresentationResult(
                    IdentitySystemProcessor(identity_system, d)
                ).show_result()
        except IndexError:
            print("Does not exisist for this order!")

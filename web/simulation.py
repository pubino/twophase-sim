"""Two-phase simplex with the Java program's dual and primal pivot rules."""

from web.truss import (
    DIRECTION_TOLERANCE,
    JavaRandom,
    SimplexProblem,
    Structure,
    parse_seed,
    parse_structure,
    ratio_test,
)

NEGATIVE_TOLERANCE = 1e-10


def most_negative(values: list[float]) -> int:
    chosen, best = -1, -NEGATIVE_TOLERANCE
    for index, value in enumerate(values):
        if value < best:
            chosen, best = index, value
    return chosen


class Simulation(SimplexProblem):
    def __init__(self, structure: Structure, seed: int) -> None:
        super().__init__(structure)
        rng = JavaRandom(seed)
        self.dual = [
            max(cost, 1.0) + rng.random() for cost in self.objective[: self.count]
        ]
        self.phase = "Phase I"

    def start_second_phase(self) -> None:
        prices = {
            row: self.objective[variable]
            for row, variable in enumerate(self.basic)
            if abs(self.objective[variable]) > DIRECTION_TOLERANCE
        }
        reduced = self.nonbasic_product(self.basis.solve_transposed(prices))
        self.dual = [-self.objective[variable] for variable in self.nonbasic]
        for index, value in reduced.items():
            self.dual[index] += value
        self.phase = "Phase II"

    def pivot(self) -> None:
        if self.phase == "Phase I":
            leave = most_negative(self.primal)
            if leave >= 0:
                dy = self.dual_direction(leave)
                enter = ratio_test(dy, self.dual)
                if enter == -1:
                    self.terminate("Infeasible")
                    return
                self.exchange(enter, leave, self.primal_direction(enter), dy)
                return
            self.start_second_phase()
        enter = most_negative(self.dual)
        if enter == -1:
            self.terminate("Optimal")
            return
        dx = self.primal_direction(enter)
        leave = ratio_test(dx, self.primal)
        if leave == -1:
            self.terminate("Unbounded")
            return
        self.exchange(enter, leave, dx, self.dual_direction(leave))


def create(parameters: str, data: str) -> Simulation:
    return Simulation(parse_structure(data), parse_seed(parameters))

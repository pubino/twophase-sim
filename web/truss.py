"""Truss linear program and pivot operations shared by the simplex demos."""

import json
from dataclasses import dataclass
from math import isfinite, sqrt

from web.basis import Basis, Column, transpose

PRESETS = (
    "house",
    "struct1",
    "struct6",
    "struct6a",
    "struct8",
    "bridge",
    "bridge2",
    "bridge3",
)
Point = tuple[float, float]
Member = tuple[int, int]
Load = tuple[int, float, float]


@dataclass(frozen=True)
class Structure:
    joints: list[Point]
    members: list[Member]
    loads: list[Load]


def parse_structure(text: str) -> Structure:
    tokens = iter(text.split())
    try:
        size = int(next(tokens))
        if not 3 <= size <= 200:
            raise ValueError
        joints = [(float(next(tokens)), float(next(tokens))) for _ in range(size)]
        count = int(next(tokens))
        if not 1 <= count <= 2000:
            raise ValueError
        members = [(int(next(tokens)), int(next(tokens))) for _ in range(count)]
        load_count = int(next(tokens))
        if not 1 <= load_count <= size:
            raise ValueError
        loads_by_joint = {
            int(next(tokens)): (float(next(tokens)), float(next(tokens)))
            for _ in range(load_count)
        }
        loads = [(i, fx, fy) for i, (fx, fy) in loads_by_joint.items()]
        if (
            next(tokens, None) is not None
            or any(not isfinite(coordinate) for joint in joints for coordinate in joint)
            or any(
                not (0 <= a < size and 0 <= b < size) or joints[a] == joints[b]
                for a, b in members
            )
            or any(
                not (2 <= i < size and isfinite(fx) and isfinite(fy))
                for i, fx, fy in loads
            )
            or not any(fx or fy for _, fx, fy in loads)
        ):
            raise ValueError
    except (ValueError, StopIteration) as error:
        raise ValueError("Could not read the structure data.") from error
    return Structure(joints, members, loads)


def product(left: list[float], right: list[float]) -> float:
    result = 0.0
    for a, b in zip(left, right, strict=True):
        result += a * b
    return result


def multiply(columns: list[Column], x: list[float], rows: int) -> list[float]:
    result = [0.0] * rows
    for column, value in zip(columns, x, strict=True):
        for row, coefficient in column:
            result[row] += coefficient * value
    return result


DIRECTION_TOLERANCE = 1e-8
PIVOT_LIMIT = 1_000_000


class JavaRandom:
    def __init__(self, seed: int) -> None:
        self.state = (seed ^ 0x5DEECE66D) & ((1 << 48) - 1)

    def bits(self, width: int) -> int:
        self.state = (self.state * 0x5DEECE66D + 11) & ((1 << 48) - 1)
        return self.state >> (48 - width)

    def random(self) -> float:
        return ((self.bits(26) << 27) + self.bits(27)) / (1 << 53)


def parse_seed(parameters: str) -> int:
    seed = json.loads(parameters)
    if type(seed) is not int or not 0 <= seed < 2**32:
        raise ValueError("Use an integer seed from 0 to 4,294,967,295.")
    return seed


def ratio_test(
    direction: dict[int, float], values: list[float], shifts: list[float] | None = None
) -> int:
    chosen, best = -1, 1e300
    for index, coefficient in direction.items():
        if coefficient > DIRECTION_TOLERANCE:
            numerator = values[index]
            if shifts is not None:
                numerator += shifts[index]
            ratio = numerator / coefficient
            if ratio < best:
                chosen, best = index, ratio
    return chosen


def move(values: list[float], direction: dict[int, float], pivot: int) -> None:
    coefficient = direction.get(pivot, 0.0)
    if coefficient == 0.0:
        raise ValueError("The simplex pivot is numerically singular.")
    scale = values[pivot] / coefficient
    for index, value in direction.items():
        values[index] -= scale * value
    values[pivot] = scale


class SimplexProblem:
    def __init__(self, structure: Structure) -> None:
        self.structure = structure
        free = len(structure.joints) - 2
        self.rows = 2 * free
        self.balance = [0.0] * self.rows
        for joint, x, y in structure.loads:
            self.balance[joint - 2] = -x
            self.balance[free + joint - 2] = -y

        self.columns: list[Column] = []
        self.costs: list[float] = []
        for a, b in structure.members:
            x1, y1 = structure.joints[a]
            x2, y2 = structure.joints[b]
            dx, dy = x2 - x1, y2 - y1
            length = sqrt(dx * dx + dy * dy)
            column = [
                (joint - 2 + offset, signed / length)
                for offset, component in ((0, dx), (free, dy))
                for joint, signed in ((a, component), (b, -component))
                if joint >= 2
            ]
            self.columns.extend((column, [(row, -coef) for row, coef in column]))
            self.costs.extend((length, length))
        self.count = len(self.columns)
        self.matrix = [*self.columns, *([(row, 1.0)] for row in range(self.rows))]
        self.transpose = transpose(self.matrix, self.rows)
        self.objective = [-cost for cost in self.costs] + [-1000.0] * self.rows
        self.basic = list(range(self.count, self.count + self.rows))
        self.nonbasic = list(range(self.count))
        self.flags = [-index - 1 for index in self.nonbasic] + list(range(self.rows))
        self.basis = Basis(self.matrix, self.basic)
        self.primal = self.balance.copy()
        self.dual: list[float] = []
        self.iteration = 0
        self.done = False
        self.last_refactored = False
        self.metric = 0.0
        self.weights = [0.0] * self.count
        self.display = self.weights.copy()
        self.weight = 0.0
        self.phase = ""

    def nonbasic_product(self, vector: dict[int, float]) -> dict[int, float]:
        products: dict[int, float] = {}
        for row, value in vector.items():
            for variable, coefficient in self.transpose[row]:
                if self.flags[variable] < 0:
                    products[variable] = (
                        products.get(variable, 0.0) + value * coefficient
                    )
        return {
            -self.flags[variable] - 1: value
            for variable, value in products.items()
            if abs(value) > DIRECTION_TOLERANCE
        }

    def primal_direction(self, enter: int) -> dict[int, float]:
        return self.basis.solve(self.matrix[self.nonbasic[enter]])

    def dual_direction(self, leave: int) -> dict[int, float]:
        return self.nonbasic_product(self.basis.solve_transposed({leave: -1.0}))

    def exchange(
        self, enter: int, leave: int, dx: dict[int, float], dy: dict[int, float]
    ) -> None:
        move(self.dual, dy, enter)
        move(self.primal, dx, leave)
        old, new = self.basic[leave], self.nonbasic[enter]
        self.basic[leave], self.nonbasic[enter] = new, old
        self.flags[old], self.flags[new] = -enter - 1, leave
        self.last_refactored = self.basis.replace(self.matrix, self.basic, leave, dx)
        self.iteration += 1
        self.weights = [0.0] * self.count
        for variable, value in zip(self.basic, self.primal, strict=True):
            if variable < self.count:
                self.weights[variable] = value
        self.weight = product(self.costs, self.weights)
        self.display = self.weights.copy()

    def terminate(self, outcome: str) -> None:
        self.done = True
        self.phase = outcome
        self.display = self.weights.copy()

    def pivot(self) -> None:
        raise NotImplementedError

    def advance(self, steps: int) -> None:
        if type(steps) is not int or not 1 <= steps <= 400:
            raise ValueError("Use 1 to 400 pivots per update.")
        for _ in range(steps):
            if self.done:
                return
            if self.iteration >= PIVOT_LIMIT:
                self.terminate("Pivot limit reached")
                return
            self.pivot()

    def frame(
        self,
    ) -> tuple[int, float, float, float, bool, list[tuple[float, float]], str]:
        actual = multiply(self.columns, self.display, self.rows)
        return (
            self.iteration,
            self.weight,
            self.metric,
            max(abs(a - b) for a, b in zip(actual, self.balance, strict=True)),
            self.done,
            list(zip(self.display[::2], self.display[1::2], strict=True)),
            self.phase,
        )

    def reference(self) -> tuple[list[Point], list[Member], list[Load]]:
        return self.structure.joints, self.structure.members, self.structure.loads

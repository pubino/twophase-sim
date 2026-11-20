"""The Java simplex solvers' ordered sparse LU and eta updates."""

Column = list[tuple[int, float]]
ZERO = 1e-14
PIVOT_TOLERANCE = 1e-9
REFACTOR_AFTER = 199


class DegreeHeap:
    def __init__(self, keys: list[int]) -> None:
        self.keys = keys.copy()
        self.nodes = [-1, *range(len(keys))]
        self.positions = list(range(1, len(keys) + 1))
        for index in range(len(keys), 0, -1):
            self.down(index)

    def swap(self, a: int, b: int) -> None:
        left, right = self.nodes[a], self.nodes[b]
        self.nodes[a], self.nodes[b] = right, left
        self.positions[left], self.positions[right] = b, a

    def down(self, index: int) -> None:
        while (child := 2 * index) < len(self.nodes):
            if (
                child + 1 < len(self.nodes)
                and self.keys[self.nodes[child + 1]] < self.keys[self.nodes[child]]
            ):
                child += 1
            if self.keys[self.nodes[index]] <= self.keys[self.nodes[child]]:
                break
            self.swap(index, child)
            index = child

    def up(self, index: int) -> None:
        while index > 1:
            parent = index // 2
            if self.keys[self.nodes[parent]] <= self.keys[self.nodes[index]]:
                break
            self.swap(index, parent)
            index = parent

    def remove(self, node: int) -> None:
        index = self.positions[node]
        replacement = self.nodes.pop()
        if index == len(self.nodes):
            return
        self.nodes[index] = replacement
        self.positions[replacement] = index
        if self.keys[node] < self.keys[replacement]:
            self.down(index)
        else:
            self.up(index)

    def update(self, node: int, key: int) -> None:
        self.keys[node] = key
        self.up(self.positions[node])
        self.down(self.positions[node])


def transpose(columns: list[Column], rows: int) -> list[Column]:
    result: list[Column] = [[] for _ in range(rows)]
    for column, entries in enumerate(columns):
        for row, value in entries:
            result[row].append((column, value))
    return result


def remove_entry(entries: Column, index: int) -> None:
    # Java replaces a removed entry with the last entry. The order breaks ties.
    for position, (neighbor, _) in enumerate(entries):
        if neighbor == index:
            last = entries.pop()
            if position < len(entries):
                entries[position] = last
            return


def inverse_order(order: list[int], size: int) -> list[int]:
    inverse = [-1] * size
    for i, index in enumerate(order):
        inverse[index] = i
    return inverse


class Factorization:
    def __init__(self, matrix: list[Column], basic: list[int]) -> None:
        size = len(basic)
        columns = [matrix[i].copy() for i in basic]
        rows = transpose(columns, size)
        heap = DegreeHeap([len(column) or size + 1 for column in columns])
        self.row_order: list[int] = []
        self.column_order: list[int] = []
        self.diagonal: list[float] = []
        lower: list[Column] = []
        upper_rows: list[Column] = []
        while len(heap.nodes) > 1:
            column = heap.nodes[1]
            if not columns[column] or heap.keys[column] == size + 2:
                break
            row = min(
                (
                    index
                    for index, value in columns[column]
                    if abs(value) > PIVOT_TOLERANCE
                ),
                key=lambda index: len(rows[index]),
                default=-1,
            )
            if row == -1:
                heap.keys[column] = size + 2
                heap.down(1)
                continue

            cross = {index: value for index, value in rows[row]}
            diagonal = cross[column]
            above = [(index, value) for index, value in rows[row] if index != column]
            below = [(index, value) for index, value in columns[column] if index != row]
            self.row_order.append(row)
            self.column_order.append(column)
            self.diagonal.append(diagonal)
            lower.append([(index, value / diagonal) for index, value in below])
            upper_rows.append(above)

            for neighbor, _ in below:
                remove_entry(rows[neighbor], column)
            for neighbor, _ in above:
                remove_entry(columns[neighbor], row)
            heap.remove(column)

            row_slots = {
                i: {j: k for k, (j, _) in enumerate(rows[i])} for i, _ in below
            }
            col_slots = {
                j: {i: k for k, (i, _) in enumerate(columns[j])} for j, _ in above
            }
            for i, value in below:
                for j, coefficient in above:
                    adjustment = value * coefficient / diagonal
                    row_slot = row_slots[i].get(j)
                    col_slot = col_slots[j].get(i)
                    if row_slot is None or col_slot is None:
                        rows[i].append((j, -adjustment))
                        columns[j].append((i, -adjustment))
                    else:
                        rows[i][row_slot] = (j, rows[i][row_slot][1] - adjustment)
                        columns[j][col_slot] = (i, columns[j][col_slot][1] - adjustment)
            for neighbor, _ in above:
                heap.update(neighbor, len(columns[neighbor]) or size + 1)

        self.rank = len(self.diagonal)
        row_used, col_used = set(self.row_order), set(self.column_order)
        self.row_order.extend(row for row in range(size) if row not in row_used)
        self.column_order.extend(col for col in range(size) if col not in col_used)
        self.row_index = inverse_order(self.row_order, size)
        self.column_index = inverse_order(self.column_order, size)
        self.lower = [
            [(self.row_index[row], value) for row, value in entries]
            for entries in lower
        ]
        self.upper_rows = [
            [(self.column_index[col], value) for col, value in entries]
            for entries in upper_rows
        ]
        self.lower_t = transpose(self.lower, size)
        self.upper = transpose(self.upper_rows, size)

    def solve(self, rhs: dict[int, float]) -> dict[int, float]:
        values = [0.0] * len(self.row_order)
        for row, value in rhs.items():
            values[self.row_index[row]] = value
        for col, entries in enumerate(self.lower):
            value = values[col]
            if value:
                for row, coefficient in entries:
                    values[row] -= coefficient * value
        values[self.rank :] = [0.0] * (len(values) - self.rank)
        for col in range(self.rank - 1, -1, -1):
            value = values[col] / self.diagonal[col]
            if value:
                for row, coefficient in self.upper[col]:
                    values[row] -= coefficient * value
            values[col] = value
        return {
            col: values[i]
            for i, col in enumerate(self.column_order)
            if abs(values[i]) > ZERO
        }

    def solve_transposed(self, rhs: dict[int, float]) -> dict[int, float]:
        values = [0.0] * len(self.column_order)
        for col, value in rhs.items():
            values[self.column_index[col]] = value
        for row, entries in enumerate(self.upper_rows):
            value = values[row] / self.diagonal[row]
            if value:
                for col, coefficient in entries:
                    values[col] -= coefficient * value
            values[row] = value
        values[self.rank :] = [0.0] * (len(values) - self.rank)
        for row in range(self.rank - 1, -1, -1):
            value = values[row]
            if value:
                for col, coefficient in self.lower_t[row]:
                    values[col] -= coefficient * value
        return {
            row: values[i]
            for i, row in enumerate(self.row_order)
            if abs(values[i]) > ZERO
        }


class Basis:
    def __init__(self, matrix: list[Column], basic: list[int]) -> None:
        self.initial = Factorization(matrix, basic)
        self.eta: list[tuple[int, dict[int, float]]] = []

    def solve(self, column: Column) -> dict[int, float]:
        values = self.initial.solve(dict(column))
        for pivot, entries in self.eta:
            for row in entries:
                values.setdefault(row, 0.0)
            scale = values[pivot] / entries[pivot]
            if scale:
                for row, coefficient in entries.items():
                    if row != pivot:
                        values[row] -= coefficient * scale
                values[pivot] = scale
        return {row: value for row, value in values.items() if abs(value) > ZERO}

    def solve_transposed(self, vector: dict[int, float]) -> dict[int, float]:
        vector = vector.copy()
        for pivot, entries in reversed(self.eta):
            value = vector.get(pivot, 0.0)
            for row, coefficient in entries.items():
                if row != pivot and row in vector:
                    value -= coefficient * vector[row]
            vector[pivot] = value / entries[pivot]
        return self.initial.solve_transposed(vector)

    def replace(
        self,
        matrix: list[Column],
        basic: list[int],
        row: int,
        direction: dict[int, float],
    ) -> bool:
        if len(self.eta) >= REFACTOR_AFTER or row not in direction:
            self.initial = Factorization(matrix, basic)
            self.eta.clear()
            return True
        self.eta.append((row, direction))
        return False

import argparse
from collections.abc import Iterator
from dataclasses import dataclass


@dataclass
class SearchResult:
    maximum_distance: int
    maximizing_sequences: list[list[int]]
    examined_sequences: int


def squared_threshold_distance(degrees: list[int]) -> int:
    """Assumes degrees are sorted in nonincreasing order."""

    n: int = len(degrees)
    zagreb_index: int = sum(degree * degree for degree in degrees)

    adjusted_degrees: list[int] = [
        degree - i for i, degree in enumerate(degrees)
    ]

    prefix_sums: list[int] = [0]

    for value in adjusted_degrees:
        prefix_sums.append(prefix_sums[-1] + value)

    positive_pair_sum: int = 0
    right: int = n - 1

    for left in range(n - 1):
        while (
            right > left
            and adjusted_degrees[left] + adjusted_degrees[right] <= 0
        ):
            right -= 1

        if right <= left:
            break

        positive_pair_sum += (
            (right - left) * adjusted_degrees[left]
            + prefix_sums[right + 1]
            - prefix_sums[left + 1]
        )

    return zagreb_index - 2 * positive_pair_sum


def integer_partitions(
    total: int,
    max_part: int
) -> Iterator[list[int]]:

    if total == 0:
        yield []
        return

    for part in range(min(total, max_part), 0, -1):
        for remainder in integer_partitions(total - part, part):
            yield [part] + remainder


def tree_degree_sequences(
    n: int,
    max_degree: int | None = None
) -> Iterator[list[int]]:

    if max_degree is None:
        max_degree = n - 1

    for partition in integer_partitions(n - 2, max_degree - 1):
        degrees: list[int] = [part + 1 for part in partition]
        number_of_leaves: int = n - len(degrees)

        degrees.extend([1] * number_of_leaves)

        yield degrees


def find_maximum(
    n: int,
    max_degree: int | None = None
) -> SearchResult:

    maximum_distance: int = -1
    maximizing_sequences: list[list[int]] = []
    examined_sequences: int = 0

    for degrees in tree_degree_sequences(n, max_degree):
        distance: int = squared_threshold_distance(degrees)
        examined_sequences += 1

        if distance > maximum_distance:
            maximum_distance = distance
            maximizing_sequences = [degrees]
        elif distance == maximum_distance:
            maximizing_sequences.append(degrees)

    return SearchResult(
        maximum_distance,
        maximizing_sequences,
        examined_sequences
    )


def print_search_result(n: int, result: SearchResult) -> None:
    print(f"Number of vertices: {n}")
    print(f"Maximum squared distance: {result.maximum_distance}")
    print(f"Examined sequences: {result.examined_sequences}")
    print("Maximizing sequences:")

    for degrees in result.maximizing_sequences:
        print(f"    {degrees}")

    print()


def main() -> None:
    parser: argparse.ArgumentParser = argparse.ArgumentParser(
        description="Exhaustive threshold-distance search over tree degree sequences."
    )
    parser.add_argument("--min-order", type=int, default=6)
    parser.add_argument("--max-order", type=int, default=34)
    parser.add_argument("--max-degree", type=int)

    args: argparse.Namespace = parser.parse_args()

    if args.min_order < 2 or args.max_order < args.min_order:
        parser.error("Require 2 <= min-order <= max-order.")

    if args.max_degree is not None:
        minimum_degree_bound: int = 1 if args.max_order == 2 else 2
        if args.max_degree < minimum_degree_bound:
            parser.error("The maximum-degree bound excludes some requested orders.")

    for n in range(args.min_order, args.max_order + 1):
        result: SearchResult = find_maximum(n, args.max_degree)
        print_search_result(n, result)


if __name__ == "__main__":
    main()

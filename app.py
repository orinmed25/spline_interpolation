"""
Cubic Spline Interpolation

This program implements Natural Cubic Spline interpolation.
It receives X and Y table values and calculates an estimated Y value
for a new X point that does not appear in the table.

Python version: 3.x
"""


def validate_input(x_values, y_values, x_new):
    """
    Validate the input values.

    Args:
        x_values (list): List of X values.
        y_values (list): List of Y values.
        x_new (int | float): New X value for interpolation.

    Raises:
        ValueError: If the input is invalid.
    """

    if not isinstance(x_values, list) or not isinstance(y_values, list):
        raise ValueError("x_values and y_values must be lists.")

    if len(x_values) != len(y_values):
        raise ValueError("x_values and y_values must have the same length.")

    if len(x_values) < 3:
        raise ValueError("At least 3 points are required for cubic spline interpolation.")

    if len(set(x_values)) != len(x_values):
        raise ValueError("X values must be unique.")

    if not all(isinstance(value, (int, float)) for value in x_values):
        raise ValueError("All X values must be numeric.")

    if not all(isinstance(value, (int, float)) for value in y_values):
        raise ValueError("All Y values must be numeric.")

    if not isinstance(x_new, (int, float)):
        raise ValueError("x_new must be numeric.")

    if x_new in x_values:
        raise ValueError("x_new already exists in the table.")

    if x_new < min(x_values) or x_new > max(x_values):
        raise ValueError("x_new must be inside the interpolation range.")


def cubic_spline_interpolation(x_values, y_values, x_new):
    """
    Calculate interpolation using Natural Cubic Spline.

    Args:
        x_values (list): Known X values.
        y_values (list): Known Y values.
        x_new (int | float): New X value to calculate.

    Returns:
        float: Estimated Y value.
    """

    validate_input(x_values, y_values, x_new)

    points = sorted(zip(x_values, y_values))
    x_values = [point[0] for point in points]
    y_values = [point[1] for point in points]

    n = len(x_values)

    h = [x_values[i + 1] - x_values[i] for i in range(n - 1)]

    alpha = [0.0] * n

    for i in range(1, n - 1):
        alpha[i] = (
            (3 / h[i]) * (y_values[i + 1] - y_values[i])
            - (3 / h[i - 1]) * (y_values[i] - y_values[i - 1])
        )

    l = [1.0] * n
    mu = [0.0] * n
    z = [0.0] * n

    for i in range(1, n - 1):
        l[i] = 2 * (x_values[i + 1] - x_values[i - 1]) - h[i - 1] * mu[i - 1]
        mu[i] = h[i] / l[i]
        z[i] = (alpha[i] - h[i - 1] * z[i - 1]) / l[i]

    a = y_values[:]
    b = [0.0] * (n - 1)
    c = [0.0] * n
    d = [0.0] * (n - 1)

    for j in range(n - 2, -1, -1):
        c[j] = z[j] - mu[j] * c[j + 1]
        b[j] = (
            (a[j + 1] - a[j]) / h[j]
            - h[j] * (c[j + 1] + 2 * c[j]) / 3
        )
        d[j] = (c[j + 1] - c[j]) / (3 * h[j])

    interval_index = None

    for i in range(n - 1):
        if x_values[i] <= x_new <= x_values[i + 1]:
            interval_index = i
            break

    if interval_index is None:
        raise ValueError("Could not find a suitable interval for x_new.")

    dx = x_new - x_values[interval_index]

    y_new = (
        a[interval_index]
        + b[interval_index] * dx
        + c[interval_index] * dx ** 2
        + d[interval_index] * dx ** 3
    )

    return y_new


def main():
    """
    Main program example.
    """

    x_table = [1, 2, 3, 4, 5]
    y_table = [2, 8, 18, 32, 50]

    x_to_find = 2.5

    try:
        result = cubic_spline_interpolation(x_table, y_table, x_to_find)

        print("Cubic Spline Interpolation")
        print("--------------------------")
        print(f"X values: {x_table}")
        print(f"Y values: {y_table}")
        print(f"Requested X value: {x_to_find}")
        print(f"Estimated Y value: {result:.6f}")

    except ValueError as error:
        print(f"Error: {error}")


if __name__ == "__main__":
    main()
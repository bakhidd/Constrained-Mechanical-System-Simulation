# Реализация физической модели в стиле Modelica на C++.
# Система: две массы, соединённые пружиной и привязанные к окружностям двумя стержнями.

import numpy as np
import matplotlib.pyplot as plt
import csv

# Параметры модели
K = 100
l = 0.5
l0 = 1
m = 1
L = 2

# Время моделирования
dt = 0.01
T = 5
N = int(T / dt)

# Начальные условия
x1 = 0.5
y1 = 0.0
x2 = 1.5
y2 = 0.0

vx1 = 0.0
vy1 = 0.5
vx2 = 0.0
vy2 = -0.5

# Вывод результатов
data = []

for i in range(N):
    t = i * dt
    dx = x2 - x1
    dy = y2 - y1
    length = np.sqrt(dx ** 2 + dy ** 2)
    C = K * (length - l0) / length

    # Составим систему уравнений на lambda1 и lambda2
    # Уравнения связей: x1^2 + y1^2 = l^2, (L - x2)^2 + y2^2 = l^2
    # Производные связей по времени -> получим систему на λ1 и λ2

    # Матрица A * lambda = b
    A = np.array([
        [x1 ** 2 + y1 ** 2, 0],
        [0, (L - x2) ** 2 + y2 ** 2]
    ])

    # Правая часть: силы от пружины
    bx1 = -C * dx
    by1 = -C * dy
    bx2 = C * dx
    by2 = C * dy

    b = np.array([
        m * (bx1) / (x1 ** 2 + y1 ** 2 + 1e-6),
        m * (bx2) / ((L - x2) ** 2 + y2 ** 2 + 1e-6)
    ])

    lambda1, lambda2 = np.linalg.solve(A, b)

    # Ускорения
    ax1 = (lambda1 * x1 - C * dx) / m
    ay1 = (lambda1 * y1 - C * dy) / m
    ax2 = (-lambda2 * (L - x2) + C * dx) / m
    ay2 = (lambda2 * y2 + C * dy) / m

    # Обновление скоростей и координат (неявный Эйлер)
    vx1 += ax1 * dt
    vy1 += ay1 * dt
    vx2 += ax2 * dt
    vy2 += ay2 * dt

    x1 += vx1 * dt
    y1 += vy1 * dt
    x2 += vx2 * dt
    y2 += vy2 * dt

    # Запись данных
    data.append([t, x1, y1, vx1, vy1, x2, y2, vx2, vy2])

# Сохраняем в CSV
with open("output1.csv", "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["t", "x1", "y1", "vx1", "vy1", "x2", "y2", "vx2", "vy2"])
    writer.writerows(data)

"/mnt/data/output1.csv"

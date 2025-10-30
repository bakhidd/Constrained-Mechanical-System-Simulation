#include <iostream>
#include <fstream>
#include <cmath>
#include <vector>
#include <iomanip> // Для форматирования вывода

// Параметры системы
const double K = 100.0;     // Жесткость пружины
const double l = 0.5;       // Длина нити
const double l0 = 1.0;      // Длина пружины
const double m = 1.0;       // Масса
const double L = 2.0;       // Расстояние между креплениями

const double dt = 0.0001;    // Шаг по времени (уменьшаем для стабильности)
const double T = 1.0;        // Общее время
const int steps = static_cast<int>(T / dt);

// Параметры для стабилизации ограничений
const double constraint_relaxation = 0.5; // Параметр релаксации для итераций
const int constraint_iterations = 50;  // Количество итераций для стабилизации ограничений

// Функция для вычисления C
double calculate_C(double x1, double y1, double x2, double y2) {
    double dx = x2 - x1;
    double dy = y2 - y1;
    double length = std::sqrt(dx * dx + dy * dy);
    if (length < 1e-9) return 0.0; // Избежать деления на ноль
    return K * (length - l0) / length;
}

// Функция для вычисления правых частей уравнений движения (ускорений)
// Здесь lambda1 и lambda2 - это уже найденные множители Лагранжа
std::vector<double> calculate_accelerations(
    double x1, double y1, double x2, double y2,
    double lambda1, double lambda2) {

    double C = calculate_C(x1, y1, x2, y2);
    double dx = x2 - x1;
    double dy = y2 - y1;

    std::vector<double> acc(4); // ax1, ay1, ax2, ay2

    acc[0] = (lambda1 * x1 - C * dx) / m;       // ax1
    acc[1] = (lambda1 * y1 - C * dy) / m;       // ay1
    acc[2] = (-lambda2 * (L - x2) + C * dx) / m; // ax2
    acc[3] = (lambda2 * y2 + C * dy) / m;       // ay2

    return acc;
}

void simulate() {
    std::ofstream out("spring_result.csv");
    out << std::fixed << std::setprecision(8); // Точность вывода
    out << "t,x1,y1,x2,y2,vx1,vy1,vx2,vy2,lambda1,lambda2\n";

    // Начальные условия (соответствуют Modelica start values)
    double x1 = 0.5, y1 = 0.0;
    double x2 = 1.5, y2 = 0.0;
    double vx1 = 0.0, vy1 = 0.5;
    double vx2 = 0.0, vy2 = -0.5;
    double lambda1 = 0.0, lambda2 = 0.0; // Начальные множители Лагранжа


    for (int i = 0; i <= steps; ++i) {
        double t = i * dt;

        // Сохраняем значения
        out << t << "," << x1 << "," << y1 << "," << x2 << "," << y2 << ",";
        out << vx1 << "," << vy1 << "," << vx2 << "," << vy2 << "," << lambda1 << "," << lambda2 << "\n";

        // --- Шаг 1: Предсказание (получение пробных значений) ---
        // Используем множители Лагранжа с предыдущего шага для вычисления текущих ускорений
        std::vector<double> current_acc = calculate_accelerations(x1, y1, x2, y2, lambda1, lambda2);
        double ax1 = current_acc[0];
        double ay1 = current_acc[1];
        double ax2 = current_acc[2];
        double ay2 = current_acc[3];

        // Интегрирование скоростей (половина шага для Velocity Verlet)
        double vx1_half = vx1 + 0.5 * dt * ax1;
        double vy1_half = vy1 + 0.5 * dt * ay1;
        double vx2_half = vx2 + 0.5 * dt * ax2;
        double vy2_half = vy2 + 0.5 * dt * ay2;

        // Интегрирование положений
        double x1_pred = x1 + dt * vx1_half;
        double y1_pred = y1 + dt * vy1_half;
        double x2_pred = x2 + dt * vx2_half;
        double y2_pred = y2 + dt * vy2_half;

        // --- Шаг 2: Итерационная стабилизация ограничений (нахождение lambda) ---
        // Мы будем корректировать положения и скорости так, чтобы ограничения выполнялись
        // Это итеративный процесс, который имитирует решение для lambda
        double x1_corr = x1_pred;
        double y1_corr = y1_pred;
        double x2_corr = x2_pred;
        double y2_corr = y2_pred;

        double vx1_corr = vx1_half;
        double vy1_corr = vy1_half;
        double vx2_corr = vx2_half;
        double vy2_corr = vy2_half;

        // Внутренний цикл для итеративной коррекции ограничений
        for (int iter = 0; iter < constraint_iterations; ++iter) {
            // Ограничения (должны быть равны 0)
            double C1_pos = (x1_corr * x1_corr + y1_corr * y1_corr) - l * l;
            double C2_pos = ((L - x2_corr) * (L - x2_corr) + y2_corr * y2_corr) - l * l;

            // Производные ограничений по координатам (для вычисления сил)
            // dC1/dx1 = 2*x1, dC1/dy1 = 2*y1
            // dC2/dx2 = -2*(L-x2), dC2/dy2 = 2*y2

            // Расчет корректирующих сил/импульсов, связанных с множителями Лагранжа
            // Эти силы будут стремиться устранить нарушения ограничений
            double lambda1_correction_force_x = 2 * x1_corr;
            double lambda1_correction_force_y = 2 * y1_corr;

            double lambda2_correction_force_x = -2 * (L - x2_corr);
            double lambda2_correction_force_y = 2 * y2_corr;

            // Вычисление дельт для множителей Лагранжа. Это упрощенная форма,
            // которая пытается найти lambda через итерации.
            // Более строгий метод требует решения линейной системы для дельт lambda.
            // Здесь мы используем идею "штрафных" сил, пропорциональных нарушению.
            double delta_lambda1 = -C1_pos / (4.0 * (x1_corr * x1_corr + y1_corr * y1_corr) * dt * dt / m + 1e-12); // Добавил малую величину для стабильности
            double delta_lambda2 = -C2_pos / (4.0 * ((L - x2_corr) * (L - x2_corr) + y2_corr * y2_corr) * dt * dt / m + 1e-12);

            // Обновление множителей Лагранжа
            lambda1 += delta_lambda1 * constraint_relaxation;
            lambda2 += delta_lambda2 * constraint_relaxation;

            // Применение корректирующих импульсов к скоростям и положениям
            // Это соответствует применению сил реакции
            // d(pos) = dt * d(vel)
            // d(vel) = dt * d(acc)
            // acc = Force/m
            // F_lambda1_x = lambda1 * x1 => d_vx1 = dt * (lambda1 * x1)/m
            // F_lambda1_y = lambda1 * y1 => d_vy1 = dt * (lambda1 * y1)/m
            // F_lambda2_x = -lambda2 * (L-x2) => d_vx2 = dt * (-lambda2 * (L-x2))/m
            // F_lambda2_y = lambda2 * y2 => d_vy2 = dt * (lambda2 * y2)/m

            // Коррекция положений (это более прямой способ заставить их удовлетворять ограничениям)
            // Это немного отличается от Modelica, но часто используется в физических движках.
            // Здесь мы "проецируем" точки на правильную сферу/окружность.
            double current_l1_len = std::sqrt(x1_corr * x1_corr + y1_corr * y1_corr);
            if (current_l1_len > 1e-9) {
                double scale = l / current_l1_len;
                x1_corr *= scale;
                y1_corr *= scale;
            }

            double current_l2_len_sq = (L - x2_corr) * (L - x2_corr) + y2_corr * y2_corr;
            if (current_l2_len_sq > 1e-9) {
                double current_l2_len = std::sqrt(current_l2_len_sq);
                double scale = l / current_l2_len;
                // Внимание: Здесь корректируем (L - x2) и y2, а не x2 и y2 напрямую
                double L_minus_x2_temp = (L - x2_corr) * scale;
                double y2_temp = y2_corr * scale;
                x2_corr = L - L_minus_x2_temp;
                y2_corr = y2_temp;
            }

            vx1_corr = (x1_corr - x1) / dt;
            vy1_corr = (y1_corr - y1) / dt;
            vx2_corr = (x2_corr - x2) / dt;
            vy2_corr = (y2_corr - y2) / dt;

            // Проверка сходимости (опционально, можно просто выполнить N итераций)
            if (std::abs(C1_pos) < 1e-7 && std::abs(C2_pos) < 1e-7) {
                break;
            }
        }

        // --- Шаг 3: Обновление скоростей (вторая половина шага Velocity Verlet) ---
        // Теперь, когда у нас есть скорректированные положения и скорости,
        // мы можем использовать их для вычисления ускорений на конец шага.
        std::vector<double> final_acc = calculate_accelerations(x1_corr, y1_corr, x2_corr, y2_corr, lambda1, lambda2);
        double ax1_final = final_acc[0];
        double ay1_final = final_acc[1];
        double ax2_final = final_acc[2];
        double ay2_final = final_acc[3];

        // Обновление скоростей на полный шаг dt
        vx1 = vx1_half + 0.5 * dt * ax1_final;
        vy1 = vy1_half + 0.5 * dt * ay1_final;
        vx2 = vx2_half + 0.5 * dt * ax2_final;
        vy2 = vy2_half + 0.5 * dt * ay2_final;

        // Обновление положений
        x1 = x1_corr;
        y1 = y1_corr;
        x2 = x2_corr;
        y2 = y2_corr;
    }

    out.close();
    std::cout << "Simulation complete. Results saved to spring_result.csv\n";
}

int main() {
    simulate();
    return 0;
}
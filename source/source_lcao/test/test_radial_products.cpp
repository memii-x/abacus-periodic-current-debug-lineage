#include "source_lcao/radial_products.h"
#include "source_base/math_integral.h"
#include <gtest/gtest.h>
#include <cmath>
#include <vector>

TEST(RadialProducts, SimpsonOrderAndTail)
{
    const int width = radial_products::lanes;
    const double step = 0.01;
    for (int size : {3, 5, 127, 6021})
    {
        std::vector<double> row(size);
        std::vector<double> panel(size * width, 0.0);
        for (int i = 0; i < size; ++i)
        {
            row[i] = std::cos(0.11 * i);
            for (int j = 0; j < width - 1; ++j)
            {
                panel[i * width + j] = std::sin((j + 1) * 0.113 * i);
            }
        }
        double results[width];
        radial_products::integrate(size, step, row.data(), panel.data(), results);
        for (int j = 0; j < width; ++j)
        {
            std::vector<double> f(size);
            for (int i = 0; i < size; ++i)
            {
                f[i] = row[i] * panel[i * width + j];
            }
            double direct = 0.0;
            ModuleBase::Integral::Simpson_Integral(size, f.data(), step, direct);
            EXPECT_DOUBLE_EQ(direct, results[j]);
        }
    }
}

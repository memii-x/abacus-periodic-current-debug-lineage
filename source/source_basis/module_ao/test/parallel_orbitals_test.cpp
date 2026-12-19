#include "gtest/gtest.h"
#include "../parallel_orbitals.h"

//--------------------------------------------------------------
//      unit test of class "Parallel_Orbitals"
//--------------------------------------------------------------
/**
 * Test functions:
 * - set_atomic_trace
 * - get_col_size
 * - get_row_size
 * - get_ncol_atom(iat)
 * - get_nrow_atom(iat)
 * - get_indexes_row
 * - get_indexes_col
 * - get_indexes_row(iat)
 * - get_indexes_col(iat)
 * 
 * the test framework is based on parallel_2d_test.cpp
*/
class TestParaO : public testing::Test
{
protected:
    int dsize;
    int my_rank = 0;
    std::vector<std::pair<int, int>> sizes{ {50, 50} , {60, 60}};
    std::vector<int> nat{ 10, 5};
    std::vector<int> nbs{ 1,2,3 };
#ifdef __MPI
    void SetUp() override
    {
        MPI_Comm_size(MPI_COMM_WORLD, &dsize);
        MPI_Comm_rank(MPI_COMM_WORLD, &my_rank);
    }
    void TearDown() override
    {
    }
#endif
};

#ifdef __MPI
TEST_F(TestParaO, LcaoSpinPartnersStayLocal)
{
    std::ofstream running;
    std::ofstream warning;
    const int first[] = {0, 26};
    for (const int requested : {0, 1, 2, 3, 5, 8})
    {
        Parallel_Orbitals po;
        ASSERT_TRUE(po.init_lcao_grid(52, 16, requested, 4, MPI_COMM_WORLD, running, warning));
        po.set_atomic_trace(first, 2, 52);
        const int width = po.get_block_size();
        if (dsize == 1 && requested > 0) { EXPECT_EQ(requested, width); }
        if (dsize > 1) { EXPECT_EQ(0, width % 2); }
        if (requested == 0 || requested == 2) { EXPECT_EQ(2, width); }
        if (requested == 5 && dsize == 4) { EXPECT_EQ(4, width); }
        EXPECT_EQ(width, po.desc[4]);
        EXPECT_EQ(width, po.desc_wfc[5]);
        for (int atom = 0; atom < 2; ++atom)
        {
            for (const auto& indices : {po.get_indexes_row(atom), po.get_indexes_col(atom)})
            {
                ASSERT_EQ(0u, indices.size() % 2);
                for (size_t i = 0; i < indices.size(); i += 2)
                {
                    EXPECT_EQ(0, indices[i] % 2);
                    EXPECT_EQ(indices[i] + 1, indices[i + 1]);
                }
            }
        }
    }
}

TEST_F(TestParaO, LcaoUsesDiagonalCommunicator)
{
    std::ofstream running;
    std::ofstream warning;
    Parallel_Orbitals isolated;
    ASSERT_TRUE(isolated.init_lcao_grid(52, 16, 3, 4, MPI_COMM_SELF, running, warning));
    EXPECT_EQ(3, isolated.get_block_size());
    for (const int basis : {500, 502, 1000, 1002})
    {
        Parallel_Orbitals po;
        ASSERT_TRUE(po.init_lcao_grid(basis, 256, 0, 4, MPI_COMM_WORLD, running, warning));
        const int expected = basis > 1000 ? 64 : (basis > 500 ? 32 : 2);
        EXPECT_EQ(expected, po.get_block_size());
    }
}

TEST_F(TestParaO, LcaoBlockFallback)
{
    std::ofstream running;
    std::ofstream warning;
    for (const int nspin : {1, 2})
    {
        Parallel_Orbitals po;
        ASSERT_TRUE(po.init_lcao_grid(52, 16, 3, nspin, MPI_COMM_WORLD, running, warning));
        EXPECT_EQ(3, po.get_block_size());
    }
    Parallel_Orbitals small;
    ASSERT_TRUE(small.init_lcao_grid(52, 16, 32, 4, MPI_COMM_WORLD, running, warning));
    const int expected = dsize == 1 ? 32 : 2;
    EXPECT_EQ(expected, small.get_block_size());
    EXPECT_EQ(expected, small.desc_wfc[4]);
    if (dsize > 1)
    {
        Parallel_Orbitals insufficient;
        EXPECT_FALSE(insufficient.init_lcao_grid(52, 2, 1, 4, MPI_COMM_WORLD, running, warning));
    }
}

TEST_F(TestParaO, Divide2D)
{
    for (auto& size : sizes)
    {
        int gr = size.first;
        int gc = size.second;
        for (auto nb : nbs)
        {
            Parallel_Orbitals po;

            for (auto mode : { 0,1 })
            {
                po.init(gr, gc, nb, MPI_COMM_WORLD, mode);
                EXPECT_EQ(po.get_block_size(), nb);

                //1. dim0 and dim1
                EXPECT_EQ(po.dim0 * po.dim1, dsize);
                if (mode)EXPECT_LE(po.dim1, po.dim0);
                else EXPECT_LE(po.dim0, po.dim1);

                //2. comm_2D
                //EXPECT_NE(po.comm_2D, MPI_COMM_NULL);

                //3. local2global and local sizes
                int lr = po.get_row_size();
                int lc = po.get_col_size();
                EXPECT_EQ(lr * lc, po.get_local_size());
                auto cal_lsize = [](const int& gsize, const int& nb, const int& np, const int& pcoord) -> int
                    {
                        int nblock = gsize / nb;
                        return nblock / np * nb + static_cast<int>(nblock % np > pcoord) * nb //full blocks' contribution
                            + static_cast<int>(nblock % np == pcoord) * (gsize % nb);   // the last block's contribution
                    };
                EXPECT_EQ(lr, cal_lsize(gr, nb, po.dim0, po.get_coord_row()));
                EXPECT_EQ(lc, cal_lsize(gc, nb, po.dim1, po.get_coord_col()));

                //4. ScaLAPACK descriptor
                EXPECT_EQ(po.desc[0], 1);
                EXPECT_EQ(po.desc[1], po.blacs_ctxt);
                EXPECT_EQ(po.desc[2], gr);
                EXPECT_EQ(po.desc[3], gc);
                EXPECT_EQ(po.desc[4], po.get_block_size());
                EXPECT_EQ(po.desc[5], po.get_block_size());
                EXPECT_EQ(po.desc[6], 0);
                EXPECT_EQ(po.desc[7], 0);
                EXPECT_EQ(po.desc[8], lr);

                //5. global2local
                auto sum_array = [&po](const int& gr, const int& gc) -> std::pair<int, int>
                {
                    int sum_row = 0; int sum_col = 0;
                    for (int i = 0; i < gr; ++i)
                        sum_row += po.global2local_row(i);
                    for (int i = 0; i < gc; ++i)
                        sum_col += po.global2local_col(i);
                    return { sum_row, sum_col };
                };
                std::pair<int, int> sumrc = sum_array(gr, gc);
                EXPECT_EQ(std::get<0>(sumrc), lr * (lr - 1) / 2 - (gr - lr));
                EXPECT_EQ(std::get<1>(sumrc), lc * (lc - 1) / 2 - (gc - lc));
                for (int i = 0;i < lr;++i)
                    for (int j = 0;j < lc;++j)
                        EXPECT_TRUE(po.in_this_processor(po.local2global_row(i), po.local2global_col(j)));
                
                //6. set_atomic_trace
                for(auto nat0 : nat)
                {
                    EXPECT_EQ(gr, gc);
                    std::vector<int> iat2iwt(nat0);
                    int nw = gr / nat0;
                    for (int i = 0; i < nat0; ++i)
                    {
                        iat2iwt[i] = i * nw;
                    }
                    po.set_atomic_trace(iat2iwt.data(), nat0, gr);
                    auto global_row_array = po.get_indexes_row();
                    auto global_col_array = po.get_indexes_col();
                    int local_index_trace_row = 0;
                    int local_index_trace_col = 0;
                    // check get_ncol_atom(iat) and get_nrow_atom(iat)
                    for (int i = 0; i < nat0; ++i)
                    {
                        auto atomic_row_array = po.get_indexes_row(i);
                        auto atomic_col_array = po.get_indexes_col(i);
                        EXPECT_EQ(po.get_ncol_atom(i), atomic_col_array.size());
                        EXPECT_EQ(po.get_nrow_atom(i), atomic_row_array.size());
                        for (int j = 0; j < atomic_row_array.size(); ++j)
                        {
                            //check global_index == global_index
                            EXPECT_EQ(atomic_row_array[j]+iat2iwt[i], global_row_array[local_index_trace_row]);
                            //check local_index == local_index
                            EXPECT_EQ(local_index_trace_row, po.global2local_row(atomic_row_array[j]+iat2iwt[i]));
                            local_index_trace_row++;
                        }
                        for (int j = 0; j < atomic_col_array.size(); ++j)
                        {
                            //check global_index == global_index
                            EXPECT_EQ(atomic_col_array[j]+iat2iwt[i], global_col_array[local_index_trace_col]);
                            //check local_index == local_index
                            EXPECT_EQ(local_index_trace_col, po.global2local_col(atomic_col_array[j]+iat2iwt[i]));
                            local_index_trace_col++;
                        }
                        
                    }
                }
            }
        }
    }
}
#else
TEST_F(TestParaO, Serial)
{
    for (auto& size : sizes)
    {
        int gr = size.first;
        int gc = size.second;

        Parallel_Orbitals po;

        //1. set dim0 and dim1
        //2. set_serial
        po.set_serial(gr, gc);
        EXPECT_EQ(po.dim0 * po.dim1, 1);
        EXPECT_EQ(po.get_row_size(), gr);
        EXPECT_EQ(po.get_col_size(), gc);
        EXPECT_EQ(po.get_local_size(), gr * gc);

        //3. global2local
        for (int i = 0;i < gr;++i)
            EXPECT_EQ(po.global2local_row(i), i);
        for (int i = 0;i < gc;++i)
            EXPECT_EQ(po.global2local_col(i), i);
        //6. set_atomic_trace
        for(auto nat0 : nat)
        {
            EXPECT_EQ(gr, gc);
            std::vector<int> iat2iwt(nat0);
            int nw = gr / nat0;
            for (int i = 0; i < nat0; ++i)
            {
                iat2iwt[i] = i * nw;
            }
            po.set_atomic_trace(iat2iwt.data(), nat0, gr);
            EXPECT_EQ(po.get_col_size(), gr);
            EXPECT_EQ(po.get_row_size(), gr);
            // check get_ncol_atom(iat) and get_nrow_atom(iat)
            for (int i = 0; i < nat0; ++i)
            {
                std::cout<<__FILE__<<__LINE__<<" i = "<<i<<" size = "<<po.get_nrow_atom(i)<<" "<<po.get_ncol_atom(i)<<std::endl;
                //EXPECT_EQ(po.get_ncol_atom(i), nw);
                //EXPECT_EQ(po.get_nrow_atom(i), nw);
            }
        }
    }
}
#endif

int main(int argc, char** argv)
{
#ifdef __MPI
    MPI_Init(&argc, &argv);
#endif
    testing::InitGoogleTest(&argc, argv);
    int result = RUN_ALL_TESTS();
#ifdef __MPI
    MPI_Finalize();
#endif
    return result;
}


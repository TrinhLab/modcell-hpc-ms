/* MPI gather for parallel module/deletion minimizers: round-robin partition + merge on rank 0 */

#include <vector>
#include "modcell.h"

extern int mpi_pe, mpi_comm_size;

std::vector<int>
assigned_indices(int population_size, int pe, int comm_size)
{
    std::vector<int> owned;
    if (comm_size <= 0 || population_size <= 0)
        return owned;
    for (int i = pe; i < population_size; i += comm_size)
        owned.push_back(i);
    return owned;
}

void
gather_minimized_population(MCproblem *mcp, Population *pop, const std::vector<int> &owned)
{
    if (mpi_comm_size <= 1)
        return;

    const size_t buf_size = migration_buffer_size(mcp);
    std::vector<unsigned char> buf(buf_size);

    if (mpi_pe == 0) {
        for (int src = 1; src < mpi_comm_size; src++) {
            std::vector<int> src_owned = assigned_indices(
                static_cast<int>(mcp->population_size), src, mpi_comm_size);
            for (int idx : src_owned) {
                MPI_Status status;
                MPI_Recv(buf.data(), static_cast<int>(buf_size), MPI_BYTE, src, idx,
                         MPI_COMM_WORLD, &status);
                deserialize_individual(mcp, &(pop->indv[idx]), buf);
            }
        }
    } else {
        for (int idx : owned) {
            serialize_individual(mcp, &(pop->indv[idx]), buf);
            MPI_Send(buf.data(), static_cast<int>(buf_size), MPI_BYTE, 0, idx,
                     MPI_COMM_WORLD);
        }
    }
}

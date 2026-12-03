#ifndef SPACE_MATRIX_ASSEMBLER_IO_
#define SPACE_MATRIX_ASSEMBLER_IO_

#include "common.h"
#include "basic_io.h"
#include "eigen_io.h"
#include "space_matrix_assembler.h"


class space_matrix_assembler_io
{
    public:

    bool can_import(string path, const grid_config & gc,
                    const space_scheme_config & ssc) const;

    void import_matrixes(
        space_matrix_assembler & sma,
        string path
    );

    void export_matrixes(
        const space_matrix_assembler & sma,
        const grid_config & gc,
        string path
    ) const;
};

#endif
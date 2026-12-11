// Expose the pinned Rust APIs to the same C timing and validation loop.
// The caller provides a decoded grid and, for limit 1, an output buffer.
mod rk {
    include!(env!("RK_SOURCE"));
}
type Grid = [u8; 81];

unsafe fn first(grid: Option<Grid>, out: *mut Grid) -> i32 {
    if let Some(g) = grid {
        out.write(g);
        1
    } else {
        0
    }
}

#[no_mangle]
pub unsafe extern "C" fn triad(p: &Grid, limit: i32, out: *mut Grid) -> i32 {
    if limit == 1 {
        first(fastdoku::triad_solve_grid(p), out)
    } else {
        fastdoku::triad_count_solutions(p, 2) as i32
    }
}

#[no_mangle]
pub unsafe extern "C" fn jcz(p: &Grid, limit: i32, out: *mut Grid) -> i32 {
    if limit == 1 {
        first(fastdoku::jcz_solve_grid(p), out)
    } else {
        fastdoku::jcz_count_solutions(p, 2) as i32
    }
}

#[no_mangle]
pub unsafe extern "C" fn auto_fd(p: &Grid, limit: i32, out: *mut Grid) -> i32 {
    match fastdoku::jcz::run(
        p,
        limit as u64,
        fastdoku::HYBRID_MAX_UNSOLVED,
        fastdoku::HYBRID_GUESS_BUDGET,
    ) {
        fastdoku::jcz::Outcome::Deferred => triad(p, limit, out),
        fastdoku::jcz::Outcome::Done(n, grid) => {
            if limit == 1 && n == 1 {
                out.write(grid.unwrap());
            }
            n as i32
        }
    }
}

#[no_mangle]
pub unsafe extern "C" fn rust_sudoku(p: &Grid, limit: i32, out: *mut Grid) -> i32 {
    let board = sudoku::Sudoku::from_bytes(*p).unwrap();
    if limit == 1 {
        first(board.some_solution().map(|g| g.to_bytes()), out)
    } else {
        board.solutions_count_up_to(2) as i32
    }
}

#[no_mangle]
pub unsafe extern "C" fn rkcr7(p: &Grid, limit: i32, out: *mut Grid) -> i32 {
    if limit != 1 {
        return -1;
    }
    let mut rows = [[0; 9]; 9];
    for (row, data) in rows.iter_mut().zip(p.chunks_exact(9)) {
        row.copy_from_slice(data);
    }
    if !rk::solve(&mut rows) {
        return 0;
    }
    out.write(rows.as_flattened().try_into().unwrap());
    1
}

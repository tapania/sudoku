// Adapt the same Rust entry points as compare.sh to the streaming C runner.
// Only the five Rust engines are exported. No C solver is called from Rust.
#![allow(dead_code)]
include!("compare.rs");

macro_rules! adapter {
    ($name:ident, $engine:expr) => {
        #[no_mangle]
        pub unsafe extern "C" fn $name(grid: &Grid, limit: i32, out: *mut u8) -> i32 {
            let (n, g) = run($engine, grid, limit as u64, false);
            if limit == 1 && n == 1 {
                ptr::copy_nonoverlapping(g.as_ptr(), out, 81);
            }
            n as i32
        }
    };
}

adapter!(triad, Triad);
adapter!(auto_fd, Auto);
adapter!(jcz, Jcz);
adapter!(rust_sudoku, RustSudoku);
adapter!(rkcr7, Rkcr7);

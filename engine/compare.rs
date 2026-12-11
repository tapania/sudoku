// Inputs are already decoded 81-byte grids. K=1 returns a grid. K=2
// measures counting only, with both witnesses checked in the preflight.
use std::{env, fs, hint::black_box, ptr, time::Instant};
mod rk {
    include!(env!("RK_SOURCE"));
}
type Grid = [u8; 81];
unsafe extern "C" {
    fn sudoku_solve(p: *const u8, k: i32, out: *mut u8) -> i32;
    fn closure_solve(p: *const u8, k: i32, out: *mut u8) -> i32;
    fn meta9(
        p: *const u8,
        k: u32,
        delay: u32,
        cap: u32,
        policy: i32,
        out: *mut u8,
        stats: *mut u64,
        features: *mut u32,
    ) -> u32;
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Engine {
    Packed,
    Closure,
    Round8,
    Auto,
    Triad,
    Jcz,
    RustSudoku,
    Rkcr7,
}
use Engine::*;

fn run(e: Engine, p: &Grid, k: u64, witness: bool) -> (u64, [u8; 162]) {
    let mut out = [0; 162];
    let mut sol = None;
    let dst = if witness || k == 1 {
        out.as_mut_ptr()
    } else {
        ptr::null_mut()
    };
    let n = match e {
        Packed => unsafe { sudoku_solve(p.as_ptr(), k as i32, dst) as u64 },
        Closure => unsafe { closure_solve(p.as_ptr(), k as i32, dst) as u64 },
        Round8 => unsafe {
            meta9(
                p.as_ptr(),
                k as u32,
                0,
                8,
                -1,
                out.as_mut_ptr(),
                ptr::null_mut(),
                ptr::null_mut(),
            ) as u64
        },
        Rkcr7 => {
            let mut rows = [[0; 9]; 9];
            for (row, data) in rows.iter_mut().zip(p.chunks_exact(9)) {
                row.copy_from_slice(data);
            }
            let ok = rk::solve(&mut rows);
            if ok {
                for (row, data) in rows.iter().zip(out.chunks_exact_mut(9)) {
                    data.copy_from_slice(row);
                }
            }
            ok as u64
        }
        RustSudoku => {
            let s = sudoku::Sudoku::from_bytes(*p).unwrap();
            if k == 1 {
                sol = s.some_solution().map(|g| g.to_bytes());
                sol.is_some() as u64
            } else {
                s.solutions_count_up_to(2) as u64
            }
        }
        Auto => match fastdoku::jcz::run(
            p,
            k,
            fastdoku::HYBRID_MAX_UNSOLVED,
            fastdoku::HYBRID_GUESS_BUDGET,
        ) {
            fastdoku::jcz::Outcome::Done(n, s) => {
                sol = s;
                n
            }
            fastdoku::jcz::Outcome::Deferred => return run(Triad, p, k, witness),
        },
        Jcz | Triad => {
            if k == 1 {
                sol = if e == Jcz {
                    fastdoku::jcz_solve_grid(p)
                } else {
                    fastdoku::triad_solve_grid(p)
                };
                sol.is_some() as u64
            } else if e == Jcz {
                fastdoku::jcz_count_solutions(p, k)
            } else {
                fastdoku::triad_count_solutions(p, k)
            }
        }
    };
    if let Some(g) = sol {
        out[..81].copy_from_slice(&g);
    }
    (n, out)
}

fn main() {
    let rounds: usize = env::var("ROUNDS").unwrap_or("9".into()).parse().unwrap();
    let mut seed = 912391u32;
    println!("corpus,k,engine,round,grids,ns,checksum");
    for path in env::args().skip(1) {
        let data = fs::read_to_string(&path).unwrap();
        let name = path.rsplit('/').next().unwrap();
        let grids: Vec<Grid> = data
            .lines()
            .map(|s| {
                let s = s.rsplit('\t').next().unwrap();
                assert!(s.len() == 81 && s.bytes().all(|c| c == b'.' || c.is_ascii_digit()));
                std::array::from_fn(|i| s.as_bytes()[i].saturating_sub(b'0'))
            })
            .collect();
        assert!(!grids.is_empty());
        for k in [1, 2] {
            let mut order = vec![Packed, Closure, Round8, Auto, Triad, Jcz, RustSudoku];
            if k == 1 {
                order.push(Rkcr7);
            }
            for (i, p) in grids.iter().enumerate() {
                let reference = fastdoku::triad_count_solutions(p, k);
                for &e in &order {
                    let (n, g) = run(e, p, k, true);
                    assert_eq!(n, reference, "{name} {} {e:?} K{k}", i + 1);
                    if k == 1 || matches!(e, Packed | Closure | Round8) {
                        for w in g.chunks_exact(81).take(n as usize) {
                            assert!(
                                fastdoku::is_valid_solution(w.try_into().unwrap(), p),
                                "{name} {} {e:?}",
                                i + 1
                            );
                        }
                        if n == 2 {
                            assert_ne!(g[..81], g[81..]);
                        }
                    }
                }
            }
            let reps = 2000usize.div_ceil(grids.len());
            for round in 0..=rounds {
                for i in (1..order.len()).rev() {
                    seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
                    order.swap(i, seed as usize % (i + 1));
                }
                for &e in &order {
                    let start = Instant::now();
                    let mut sum = 0;
                    for _ in 0..reps {
                        for p in &grids {
                            let (n, g) = run(e, black_box(p), k, false);
                            sum += n;
                            if k == 1 {
                                sum += black_box(&g)[40] as u64;
                            }
                        }
                    }
                    let ns = start.elapsed().as_nanos();
                    if round > 0 {
                        println!("{name},{k},{e:?},{round},{},{ns},{sum}", reps * grids.len());
                    }
                }
            }
        }
    }
}

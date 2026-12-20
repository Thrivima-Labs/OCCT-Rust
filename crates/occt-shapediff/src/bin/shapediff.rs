//! shapediff a.brep b.brep [--json] [--tol T] [--edge-samples N] [--face-samples N] [--no-measures] [--no-hausdorff] [--max-diffs N]
//!
//! Exit status: 0 IDENTICAL, 1 EQUIVALENT, 2 DIFFERENT, 3 usage or read error.

use occt_shapediff::{compare_files, Options, Verdict};

fn usage() -> ! {
    eprintln!(
        "usage: shapediff A.brep B.brep [--json] [--tol T] [--edge-samples N] [--face-samples N] \
         [--no-measures] [--no-hausdorff] [--max-diffs N]\n\
         exit status: 0 IDENTICAL, 1 EQUIVALENT, 2 DIFFERENT, 3 error"
    );
    std::process::exit(3)
}

fn main() {
    let mut files = Vec::new();
    let mut json = false;
    let mut max_diffs = 1000usize;
    let mut o = Options::default();
    let mut args = std::env::args().skip(1);
    while let Some(a) = args.next() {
        let mut val = |name: &str| -> f64 {
            args.next().and_then(|v| v.parse().ok()).unwrap_or_else(|| {
                eprintln!("{name} needs a number");
                usage()
            })
        };
        match a.as_str() {
            "--json" => json = true,
            "--tol" => o.tolerance = val("--tol"),
            "--edge-samples" => o.edge_samples = val("--edge-samples") as usize,
            "--face-samples" => o.face_samples = val("--face-samples") as usize,
            "--max-diffs" => max_diffs = val("--max-diffs") as usize,
            "--no-measures" => o.measures = false,
            "--no-hausdorff" => o.hausdorff = false,
            "-h" | "--help" => usage(),
            _ if a.starts_with("--") => usage(),
            _ => files.push(a),
        }
    }
    if files.len() != 2 {
        usage();
    }
    let r = match compare_files(files[0].as_ref(), files[1].as_ref(), &o) {
        Ok(r) => r,
        Err(e) => {
            eprintln!("shapediff: {e}");
            std::process::exit(3)
        }
    };
    if json {
        println!("{}", serde_json::to_string_pretty(&r.json(max_diffs)).unwrap());
    } else {
        print!("{}", r.text());
    }
    std::process::exit(match r.verdict {
        Verdict::Identical => 0,
        Verdict::Equivalent => 1,
        Verdict::Different => 2,
    })
}

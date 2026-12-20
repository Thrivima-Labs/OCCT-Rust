//! goldens/sewing_cell.json (oracle/sewing_cell.cpp): NCollection_CellFilter<BRepBuilderAPI_VertexInspector>
//! exact index-list agreement (including insertion/inspection order).
use occt_gp::XYZ;
use occt_sewing::cell_filter::{CellFilter, VertexInspector};
use occt_testkit::{f, fa};

#[test]
fn cell_filter_matches_occt() {
    let mut cases = 0usize;
    let mut queries = 0usize;
    let mut hits = 0usize;

    for (ci, case) in occt_testkit::golden("sewing_cell").iter().enumerate() {
        cases += 1;
        let tol = f(&case["tol"]);
        let mut ins = VertexInspector::new(tol);
        let mut cf = CellFilter::new(tol);
        for (i, pv) in case["pts"].as_array().unwrap().iter().enumerate() {
            let p = fa::<3>(pv);
            let xyz = XYZ::new(p[0], p[1], p[2]);
            ins.add(xyz);
            cf.add((i + 1) as i32, &xyz);
        }
        for (qi, qv) in case["qs"].as_array().unwrap().iter().enumerate() {
            queries += 1;
            let q = fa::<3>(&qv["q"]);
            let qxyz = XYZ::new(q[0], q[1], q[2]);
            let pmin = VertexInspector::shift(&qxyz, -tol);
            let pmax = VertexInspector::shift(&qxyz, tol);
            ins.clear_res_list();
            ins.set_current(qxyz);
            cf.inspect_box(&pmin, &pmax, &mut ins);
            let want: Vec<i32> = qv["r"].as_array().unwrap().iter().map(|x| x.as_i64().unwrap() as i32).collect();
            assert_eq!(ins.res_ind(), want.as_slice(), "case {ci} query {qi} mismatch");
            hits += want.len();
        }
    }

    println!("sewing_cell: {cases} cases, {queries} queries, {hits} hit indices exact (0 mismatches)");
    assert!(hits > 0);
}

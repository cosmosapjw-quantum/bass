use crate::rec_integrated::{
    autonomous::{optical_points, reference_audit, run_graph},
    math::read_f64,
};
use std::io::Write;

pub fn patch(mesh: usize, label: &str) -> Result<Option<Vec<u8>>, String> {
    if label == "base" {
        return Ok(None);
    }
    let (raw, delta): (&[u8], &[u8]) = match (mesh, label) {
        (8, "old") => (
            include_bytes!("../data/rec_autonomous/graph8.bin"),
            include_bytes!("../data/rec_autonomous/bass_delta_8_old.bin"),
        ),
        (8, "new") => (
            include_bytes!("../data/rec_autonomous/graph8.bin"),
            include_bytes!("../data/rec_autonomous/bass_delta_8_new.bin"),
        ),
        (16, "old") => (
            include_bytes!("../data/rec_autonomous/graph16.bin"),
            include_bytes!("../data/rec_autonomous/bass_delta_16_old.bin"),
        ),
        (16, "new") => (
            include_bytes!("../data/rec_autonomous/graph16.bin"),
            include_bytes!("../data/rec_autonomous/bass_delta_16_new.bin"),
        ),
        _ => return Err("graph variant".into()),
    };
    let mut r = read_f64(raw);
    let d = read_f64(delta);
    let m = r[0] as usize;
    let n = r[1] as usize;
    if d[0] != r[0] || d[1] != r[1] || d[2] != 3. {
        return Err("delta identity".into());
    }
    let mut o = 3;
    let mut seen = vec![false; m];
    for _ in 0..3 {
        let i = d[o] as usize;
        let j = 2 + n + i * (3 + n * n);
        if i >= m || seen[i] || r[j..j + 3] != d[o + 1..o + 4] {
            return Err("state identity".into());
        }
        seen[i] = true;
        let k = d[o + 4] as usize;
        o += 5;
        let mut last = None;
        for _ in 0..k {
            let a = d[o] as usize;
            let b = d[o + 1] as usize;
            let v = d[o + 2];
            o += 3;
            if a >= b
                || b >= n
                || !v.is_finite()
                || v < 0.
                || last.is_some_and(|q: (usize, usize)| q >= (a, b))
            {
                return Err("edge delta domain".into());
            }
            r[j + 3 + a * n + b] = v;
            r[j + 3 + b * n + a] = v;
            last = Some((a, b));
        }
    }
    if o != d.len() {
        return Err("delta length".into());
    }
    Ok(Some(r.into_iter().flat_map(f64::to_le_bytes).collect()))
}
pub fn execute(a: &[String]) -> Result<(), String> {
    if a.get(1).map(String::as_str) == Some("audit") {
        println!("{:?}", reference_audit()?);
        return Ok(());
    }
    if a.len() != 7 {
        return Err("label mesh span nprep prescribed finite".into());
    }
    let mesh = a[2].parse::<usize>().map_err(|e| e.to_string())?;
    let span = a[3].parse::<f64>().map_err(|e| e.to_string())?;
    let n = a[4].parse::<usize>().map_err(|e| e.to_string())?;
    let prescribed = a[5].parse::<usize>().map_err(|e| e.to_string())?;
    let finite = a[6].parse::<usize>().map_err(|e| e.to_string())?;
    let graph = patch(mesh, &a[1])?;
    let group = match mesh {
        8 => 281,
        16 => 561,
        _ => return Err("mesh".into()),
    };
    let mut buf = vec![];
    let status = run_graph(
        span,
        n,
        mesh,
        group,
        prescribed,
        16,
        &mut buf,
        if finite == 0 { None } else { Some(finite) },
        graph.as_deref(),
    );
    let s = String::from_utf8(buf).map_err(|e| e.to_string())?;
    let mut lines = s.lines();
    let header = lines.next().ok_or("no trajectory")?;
    let rows: Vec<_> = lines.collect();
    let pairs = rows
        .iter()
        .map(|l| {
            let v: Vec<_> = l.split(',').collect();
            Ok((
                v[1].parse::<f64>().map_err(|e| e.to_string())?,
                v[2].parse::<f64>().map_err(|e| e.to_string())?,
            ))
        })
        .collect::<Result<Vec<_>, String>>()?;
    let op = optical_points(&pairs)?;
    let mut out = std::io::stdout().lock();
    writeln!(out, "{header},redshift,kappa_u,H_s").map_err(|e| e.to_string())?;
    for (l, q) in rows.iter().zip(op) {
        writeln!(out, "{l},{:.17e},{:.17e},{:.17e}", q[0], q[1], q[2])
            .map_err(|e| e.to_string())?;
    }
    status
}

#[cfg(feature = "kira")]
fn execute_expression<T>(
    cli: &Cli,
    matrix: kira_matrix::integration::ExpressionView<'_, T>,
    stdout: &mut impl Write,
) -> CliResult
where
    T: Value + ExactCast,
    T::Sum: std::fmt::Display,
{
    validate_values(cli, matrix.data)?;
    let shape = matrix.shape;
    let input = cli.command.input();
    let features = matrix.feature_ids.or(matrix.gene_names);
    if identity::needed(cli) {
        if let Some(ids) = features {
            input
                .resolved_features
                .set(ids.to_vec())
                .map_err(|_| "feature axis already assigned")?;
        }
        if let Some(ids) = matrix.sample_names {
            input
                .resolved_observations
                .set(ids.to_vec())
                .map_err(|_| "observation axis already assigned")?;
        }
    }
    identity::resolve(cli, shape, Direction::Columns)?;
    match &cli.command {
        Command::Obs(_) | Command::Var(_) => {
            let ids = if matches!(cli.command, Command::Obs(_)) {
                matrix.sample_names
            } else if input.symbols {
                matrix.gene_names
            } else {
                features
            };
            let ids = ids.ok_or("expression cache has no names for the requested axis")?;
            for id in ids {
                writeln!(stdout, "{id:?}")?;
            }
        }
        Command::Shape(_) => writeln!(stdout, "{}\t{}", shape.rows, shape.cols)?,
        Command::Inspect(_) => {
            writeln!(stdout, "rows\t{}", shape.rows)?;
            writeln!(stdout, "columns\t{}", shape.cols)?;
            writeln!(stdout, "orientation\t{}", Orientation::GenesBySamples)?;
            writeln!(stdout, "layout\tdense-row-major")?;
            writeln!(stdout, "dtype\t{:?}", T::DTYPE)?;
            writeln!(stdout, "mode\t{:?}", matrix.mode)?;
            writeln!(stdout, "transform_kind\t{:?}", matrix.transform.kind)?;
            writeln!(stdout, "log_base\t{:?}", matrix.transform.log_base)?;
            writeln!(stdout, "scale_factor\t{}", matrix.transform.scale_factor)?;
            writeln!(stdout, "pseudocount\t{}", matrix.transform.pseudocount)?;
        }
        Command::Validate(_) => writeln!(stdout, "valid")?,
        Command::Sum(query) => {
            let zero = T::Sum::default();
            let sum = |total: T::Sum, value: &T| total.add(value.widen());
            match query.axis {
                None => writeln!(stdout, "{}", matrix.data.iter().try_fold(zero, sum)?)?,
                Some(Direction::Rows) => {
                    check_axis_length(shape, Direction::Rows, cli.max_segments)?;
                    let cols = usize::try_from(shape.cols)?;
                    if cols == 0 {
                        for _ in 0..shape.rows {
                            writeln!(stdout, "{zero}")?;
                        }
                    } else {
                        for row in matrix.data.chunks_exact(cols) {
                            writeln!(stdout, "{}", row.iter().try_fold(zero, sum)?)?;
                        }
                    }
                }
                Some(Direction::Columns) => {
                    check_axis_length(shape, Direction::Columns, cli.max_segments)?;
                    let cols = usize::try_from(shape.cols)?;
                    if cols != 0 {
                        let mut sums = Vec::new();
                        sums.try_reserve_exact(cols)?;
                        sums.resize(cols, zero);
                        for row in matrix.data.chunks_exact(cols) {
                            for (total, value) in sums.iter_mut().zip(row) {
                                *total = sum(*total, value)?;
                            }
                        }
                        for total in sums {
                            writeln!(stdout, "{total}")?;
                        }
                    }
                }
            }
        }
        _ => return Err("expr.bin supports inspect, shape, validate, sum, obs and var".into()),
    }
    Ok(())
}

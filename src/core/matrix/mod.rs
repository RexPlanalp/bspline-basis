use super::BSplineScalar;

#[cfg(test)]
mod tests;

pub struct BandMatrix<S: BSplineScalar> {
    nrows: usize,
    ncols: usize,
    bandwidth: usize,
    data: Vec<S>,
}

impl<S: BSplineScalar> BandMatrix<S> {
    pub fn from_fn<F>(size: usize, bandwidth: usize, mut element: F) -> Self
    where
        F: FnMut(usize, usize) -> S,
    {
        let stride = bandwidth
            .checked_mul(2)
            .and_then(|n| n.checked_add(1))
            .expect("band storage stride overflow");
        let length = size
            .checked_mul(stride)
            .expect("band storage length overflow");
        let mut data = vec![S::zero(); length];
        for col in 0..size {
            let start = col.saturating_sub(bandwidth);
            let end = col.saturating_add(bandwidth).saturating_add(1).min(size);
            for row in start..end {
                let band_row = if row >= col {
                    bandwidth + (row - col)
                } else {
                    bandwidth - (col - row)
                };
                data[col * stride + band_row] = element(row, col);
            }
        }
        Self {
            nrows: size,
            ncols: size,
            bandwidth,
            data,
        }
    }

    pub fn dimensions(&self) -> (usize, usize) {
        (self.nrows, self.ncols)
    }

    pub fn as_slice(&self) -> &[S] {
        self.data.as_slice()
    }

    pub fn into_vec(self) -> Vec<S> {
        self.data
    }

    pub fn get(&self, row: usize, col: usize) -> Option<S> {
        let (nrows, ncols) = self.dimensions();

        if !(0..nrows).contains(&row) || !(0..ncols).contains(&col) {
            return None;
        }

        if row.abs_diff(col) > self.bandwidth {
            return Some(S::zero());
        }

        let band_row = if row >= col {
            self.bandwidth + (row - col)
        } else {
            self.bandwidth - (col - row)
        };

        let stride = 2 * self.bandwidth + 1;
        Some(self.data[col * stride + band_row])
    }

    pub fn bandwidth(&self) -> usize {
        self.bandwidth
    }
}

# Additional forward phase choices for the shifted roof at 2.26

The contact geometry is the horizontal translation \(Y(x-1/8)\) at native radius \(113/50\). Use \(W=(69/64)Q\) as the preliminary enclosure. Each listed forward panel has lower offset zero. The height, slope, curvature limits and axial cuts are those of the original shifted run. [Shifted roof verifier](265-shifted-roof.py)

The additional phase/optical choices target monopole directions where the original bank was weakest near the lower strip edge. The fitting step evaluated both endpoints and the midpoint of the abscissa panel at offsets 0 and 0.035, including the curvature floor, the singular endpoint and four interior curvature fractions. Real optimizations supplied candidate rows, encoded by the integers \((128\lambda,1024\eta,64k)\). The verifier reuses the complete outward shifted-graph test and all positive-order tail terms. The angular selection, witness regularization and interpolation checks cover unrestricted physical monopoles independently of the fitting samples. [Exact row coefficients](269-shifted-rows.json) · [Replacement verifier](269-forward-shift.py)

The 13 replacement panels are 62–69, 71–74 and 99. All closed on 983 spatial rectangles, 6,036 curvature leaves and 1,176,563 projective nodes on the accepted spatial cells. Together with the already closed shifted panels these complete every forward index 61–101. [Replacement replay](269-forward-replay.tsv)

```sh
OPENBLAS_NUM_THREADS=1 uv run --offline --no-project --with-requirements requirements.txt python -IB scratchpad/unconditional-round/269-forward-shift.py --jobs 12
```

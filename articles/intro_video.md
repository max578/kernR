# Video: what is a kernel, and how do you choose its width?

This video explains what a kernel is and how to choose its width, using
John Snow’s map of the 1854 cholera outbreak around Broad Street in
London. Each of the 578 deaths on the map becomes a small bump, and the
bumps add up to a map of where the deaths were concentrated. Changing
the width of the bump, and then its shape, shows which of the two
matters more.

It includes the formulas for bias, variance and the best width, the
reason why kernel tests usually use the Gaussian kernel, a comparison of
three rules for choosing the width, and the R code.

[Download the video (MP4, 39
MB)](https://max578.github.io/kernR/video/kernR_intro.mp4)

The video has English captions, which you can switch on in the player.

The tests in kernR are based on the same kernels. To run a first test,
start with
[`vignette("kernR-quickstart", package = "kernR")`](https://max578.github.io/kernR/articles/kernR-quickstart.md).

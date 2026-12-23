# PHASE v7.6.6

- **PSI suitability at coasts and islands.** The orbit/grid check for terrain screening accounts for sea pixels that SNAP positions at zero height even when the exported elevation band contains a value interpolated from the coast. It tolerates a small number of shoreline samples and still rejects a shifted radar grid.

For an existing complete Sentinel-1 export, open **Preprocessing → PSI suitability** and choose **Build quality map** to regenerate the screening without reprocessing the stack.

Select **Check for updates** in the hub or download the installer for your platform. The macOS installer targets Apple Silicon and is ad-hoc signed.

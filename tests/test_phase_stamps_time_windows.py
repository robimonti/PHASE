def test_installer_seeds_independent_time_window_defaults(phase_root):
    installer = (phase_root / "installer" / "install-phase.ps1").read_text(
        encoding="utf-8"
    )

    assert '"    weed_time_win = 730;"' in installer
    assert '"    unwrap_time_win = 730;"' in installer
    assert '"    scn_time_win = 365;"' in installer
    assert (
        "'time_span', 'weed_time_win', 'unwrap_time_win', 'scn_time_win', "
        "'year_0'"
    ) in installer

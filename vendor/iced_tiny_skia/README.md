# `iced_tiny_skia`, with fixes

This folder is a copy of [`iced_tiny_skia`](https://crates.io/crates/iced_tiny_skia) 0.14.1, the software renderer of [iced](https://github.com/iced-rs/iced). genie draws with it on a computer without a graphics card. `Cargo.toml` of genie puts the copy in place of the crate from crates.io.

iced draws only the parts of the window that changed. In release 0.14.1, some of these parts were wrong:

- The shadow of a card was drawn again over the shadow that was there, so the card got darker with each change until nobody could read it.
- A change at the edge of a card cut its shadow, and a card that closed left the edge of its shadow behind.
- A new label left a part of the last label behind, unless its position was at its top left corner.
- The labels of a canvas that moved stayed at the old place too.
- All shapes of a canvas counted as changed in each drawing, and the shapes around a circle made hundreds of parts. A circular view of a human genome took 19 seconds for each move of the pointer.
- A flat line in a canvas counted as empty, so a new one did not show.
- A part could stop in the middle of a pixel. The shapes at its edge were then drawn there again, over the old ones.

The fixes are in `src/engine.rs`, `src/layer.rs`, `src/lib.rs`, `src/primitive.rs` and `src/window/compositor.rs`. The test `crates/genie/tests/software_renderer.rs` draws only the changed parts, and compares the result with a drawing of the whole window.

## Removal of this copy

Do these steps for each new release of `iced_tiny_skia`:

1. Remove the `[patch.crates-io]` part from `Cargo.toml` of genie.
2. Run `cargo update -p iced_tiny_skia`, and then `cargo test -p genie --test software_renderer`.
3. If the test passes, delete this folder. If it fails, copy the new release here and make the fixes again.

## License

`iced_tiny_skia` has the MIT License. The text is in [LICENSE](LICENSE), from the crate iced 0.14.0, because `iced_tiny_skia` comes without a file for it.

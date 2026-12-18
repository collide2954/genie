//! The numbers of the controls that move and zoom a view. The app and the web viewer both use
//! them, so a view moves in the same way in both.

/// The zoom of a double click and of the + and - keys.
pub const ZOOM: f32 = 2.0;
/// The share of the view that an arrow key moves.
pub const STEP: f32 = 0.25;
/// The share of the view that an arrow key moves with Shift.
pub const PAGE: f32 = 1.0;
/// The pixels of a line of the mouse wheel.
pub const LINE: f32 = 40.0;
/// The zoom of the wheel. A turn of the wheel by p pixels zooms the view by e to the power of p
/// times this number.
pub const ZOOM_RATE: f32 = 0.005;

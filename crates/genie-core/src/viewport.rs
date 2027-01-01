use crate::{Region, Span};

pub const MAX_PIXELS_PER_BASE: f64 = 32.0;
const NOISE: f64 = 1e-4;

#[must_use]
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Viewport {
    /// The first position that the view can show. It is 0, except in a view of a part.
    first: u64,
    length: u64,
    width: f64,
    start: f64,
    scale: f64,
}

impl Viewport {
    pub fn new(length: u64, width: f64) -> Self {
        Self::part(Region::between(0, length), width)
    }

    /// A view that shows only a part of a contig, with the positions of the contig. An example is
    /// a web page that has a short piece of a chromosome.
    pub fn part(part: Region, width: f64) -> Self {
        Self {
            first: part.start(),
            length: part.end(),
            width: width.max(1.0),
            start: part.start() as f64,
            scale: f64::INFINITY,
        }
        .clamped()
    }

    pub fn first(self) -> u64 {
        self.first
    }

    pub fn length(self) -> u64 {
        self.length
    }

    pub fn width(self) -> f64 {
        self.width
    }

    pub fn start(self) -> f64 {
        self.start
    }

    pub fn end(self) -> f64 {
        self.start + self.span()
    }

    pub fn scale(self) -> f64 {
        self.scale
    }

    pub fn span(self) -> f64 {
        self.width * self.scale
    }

    pub fn center(self) -> f64 {
        self.start + self.span() / 2.0
    }

    pub fn lerp(self, to: Self, t: f64) -> Self {
        if t <= 0.0 {
            return self;
        }
        if t >= 1.0 {
            return to;
        }
        let scale = (self.scale.ln() + (to.scale.ln() - self.scale.ln()) * t).exp();
        let center = self.center() + (to.center() - self.center()) * t;
        Self {
            start: center - to.width * scale / 2.0,
            scale,
            ..to
        }
        .clamped()
    }

    pub fn to_px(self, bp: f64) -> f64 {
        (bp - self.start) / self.scale
    }

    pub fn to_bp(self, px: f64) -> f64 {
        self.start + px * self.scale
    }

    pub fn visible(self) -> Region {
        let first = self.first as f64;
        let start = (self.start + NOISE).floor().max(first) as u64;
        let end = (self.end() - NOISE).ceil().max(first) as u64;
        Region::between(start.min(self.length), end.min(self.length))
    }

    pub fn show(self, region: Region) -> Self {
        let length = region.len() as f64;
        let center = region.start() as f64 + length / 2.0;
        Self {
            scale: self.limit(length / self.width),
            ..self
        }
        .center_on(center)
    }

    pub fn center_on(self, position: f64) -> Self {
        Self {
            start: position - self.span() / 2.0,
            ..self
        }
        .clamped()
    }

    pub fn pan(self, dx: f64) -> Self {
        Self {
            start: self.start - dx * self.scale,
            ..self
        }
        .clamped()
    }

    pub fn zoom(self, factor: f64, anchor: f64) -> Self {
        let position = self.to_bp(anchor);
        let scale = self.limit(self.scale / factor);
        Self {
            start: position - anchor * scale,
            scale,
            ..self
        }
        .clamped()
    }

    pub fn jump(self, span: Span) -> Self {
        match span {
            Span::Whole => Self::part(Region::between(self.first, self.length), self.width),
            Span::Position(position) => self.center_on(position as f64 + 0.5),
            Span::Region(region) => self.show(region),
        }
    }

    pub fn retarget(self, length: u64) -> Self {
        Self {
            first: 0,
            length,
            start: 0.0,
            ..self
        }
        .clamped()
    }

    pub fn resize(self, width: f64) -> Self {
        Self {
            width: width.max(1.0),
            ..self
        }
        .clamped()
    }

    /// The number of positions that the view can show.
    fn room(self) -> f64 {
        self.length.saturating_sub(self.first) as f64
    }

    fn limit(self, scale: f64) -> f64 {
        let min = 1.0 / MAX_PIXELS_PER_BASE;
        scale.clamp(min, (self.room() / self.width).max(min))
    }

    fn clamped(self) -> Self {
        let scale = self.limit(self.scale);
        let span = self.width * scale;
        let (first, room) = (self.first as f64, self.room());
        let start = if span >= room {
            first + (room - span) / 2.0
        } else {
            self.start.clamp(first, first + room - span)
        };
        Self {
            start,
            scale,
            ..self
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{MAX_PIXELS_PER_BASE, Viewport};
    use crate::{Region, Span};

    fn region(start: u64, end: u64) -> Region {
        Region::new(start, end).unwrap()
    }

    fn assert_close(actual: f64, expected: f64) {
        assert!(
            (actual - expected).abs() < 1e-9,
            "{actual} is not {expected}"
        );
    }

    fn zoomed_in() -> Viewport {
        Viewport::new(1_000, 100.0).show(region(400, 500))
    }

    #[test]
    fn starts_with_whole_contig() {
        let viewport = Viewport::new(1_000, 100.0);
        assert_close(viewport.width(), 100.0);
        assert_close(viewport.start(), 0.0);
        assert_close(viewport.scale(), 10.0);
        assert_eq!(viewport.visible(), region(0, 1_000));
    }

    #[test]
    fn converts_between_bases_and_pixels() {
        let viewport = Viewport::new(1_000, 100.0);
        assert_close(viewport.to_px(500.0), 50.0);
        assert_close(viewport.to_bp(50.0), 500.0);
    }

    #[test]
    fn show_fits_region() {
        let viewport = zoomed_in();
        assert_close(viewport.start(), 400.0);
        assert_close(viewport.scale(), 1.0);
    }

    #[test]
    fn visible_regions_ignore_rounding_noise() {
        let viewport = Viewport::new(1_000, 499.5);
        let shown = |start, end| viewport.show(region(start, end)).visible();
        assert_eq!(shown(0, 500), region(0, 500));
        assert_eq!(shown(500, 1_000), region(500, 1_000));
        let wide = Viewport::new(250_000_000, 333.3);
        let start = 200_000_001;
        assert_eq!(
            wide.show(region(start, start + 777)).visible(),
            region(start, start + 777)
        );
    }

    #[test]
    fn show_centers_regions_smaller_than_max_zoom() {
        let viewport = Viewport::new(1_000, 100.0).show(region(400, 401));
        assert_close(viewport.scale(), 1.0 / MAX_PIXELS_PER_BASE);
        assert_close(viewport.to_px(400.5), 50.0);
    }

    #[test]
    fn pan_moves_content_with_the_pointer() {
        let close = Viewport::new(1_000, 100.0).show(region(400, 450));
        assert_close(close.pan(10.0).start(), 395.0);
        assert_close(zoomed_in().pan(10.0).start(), 390.0);
        assert_close(zoomed_in().pan(-10.0).start(), 410.0);
    }

    #[test]
    fn pan_stops_at_contig_ends() {
        assert_close(zoomed_in().pan(1e9).start(), 0.0);
        assert_close(zoomed_in().pan(-1e9).start(), 900.0);
    }

    #[test]
    fn zoom_keeps_anchor_fixed() {
        let viewport = zoomed_in().zoom(2.0, 50.0);
        assert_close(viewport.scale(), 0.5);
        assert_close(viewport.to_bp(50.0), 450.0);
    }

    #[test]
    fn zoom_stops_at_limits() {
        assert_close(
            zoomed_in().zoom(1e9, 50.0).scale(),
            1.0 / MAX_PIXELS_PER_BASE,
        );
        let out = zoomed_in().zoom(1e-9, 50.0);
        assert_close(out.scale(), 10.0);
        assert_close(out.start(), 0.0);
    }

    #[test]
    fn center_keeps_scale() {
        assert_close(zoomed_in().center_on(800.0).start(), 750.0);
        assert_close(zoomed_in().center_on(990.0).start(), 900.0);
    }

    #[test]
    fn resize_keeps_start_and_scale() {
        let wider = zoomed_in().resize(200.0);
        assert_close(wider.start(), 400.0);
        assert_eq!(wider.visible(), region(400, 600));
        let widest = zoomed_in().resize(2_000.0);
        assert_close(widest.scale(), 0.5);
        assert_eq!(widest.visible(), region(0, 1_000));
    }

    #[test]
    fn visible_rounds_outward() {
        let viewport = Viewport::new(1_000, 100.0).show(region(400, 500)).pan(-0.5);
        assert_eq!(viewport.visible(), region(400, 501));
    }

    #[test]
    fn jump_to_whole_contig_shows_everything() {
        let viewport = zoomed_in().jump(Span::Whole);
        assert_close(viewport.start(), 0.0);
        assert_close(viewport.scale(), 10.0);
    }

    #[test]
    fn jump_to_position_centers_its_base_at_current_zoom() {
        let viewport = zoomed_in().jump(Span::Position(800));
        assert_close(viewport.scale(), 1.0);
        assert_close(viewport.to_bp(50.0), 800.5);
    }

    #[test]
    fn jump_to_region_shows_it() {
        let viewport = Viewport::new(1_000, 100.0).jump(Span::Region(region(400, 500)));
        assert_close(viewport.start(), 400.0);
        assert_close(viewport.scale(), 1.0);
    }

    #[test]
    fn retarget_keeps_width_and_zoom() {
        let viewport = zoomed_in().retarget(2_000);
        assert_close(viewport.scale(), 1.0);
        assert_close(viewport.start(), 0.0);
        assert_eq!(viewport.length(), 2_000);
    }

    #[test]
    fn retarget_limits_zoom_to_the_new_contig() {
        let viewport = Viewport::new(1_000, 100.0).retarget(500);
        assert_close(viewport.scale(), 5.0);
    }

    #[test]
    fn retarget_shows_a_contig_from_its_first_base() {
        let part = Viewport::part(region(400, 500), 100.0);
        assert_eq!(part.first(), 400);
        assert_eq!(part.retarget(2_000).first(), 0);
    }

    #[test]
    fn lerp_ends_exactly_at_both_viewports() {
        let from = Viewport::new(1_000, 100.0);
        let to = zoomed_in();
        assert_eq!(from.lerp(to, 0.0), from);
        assert_eq!(from.lerp(to, 1.0), to);
    }

    #[test]
    fn lerp_zooms_geometrically() {
        let from = Viewport::new(1_000, 100.0).show(region(400, 600));
        let to = Viewport::new(1_000, 100.0).show(region(450, 550));
        let middle = from.lerp(to, 0.5);
        assert_close(middle.scale(), 2_f64.sqrt());
        assert_close(middle.center(), 500.0);
    }

    #[test]
    fn lerp_moves_the_center_linearly() {
        let to = zoomed_in().pan(-200.0);
        assert_close(zoomed_in().lerp(to, 0.25).center(), 500.0);
    }

    #[test]
    fn a_view_of_a_part_stays_in_the_part() {
        let part = Viewport::part(region(1_000, 2_000), 100.0);
        assert_eq!(part.visible(), region(1_000, 2_000));
        assert_eq!(part.first(), 1_000);
        let zoomed = part.show(region(1_400, 1_500));
        assert_close(zoomed.start(), 1_400.0);
        assert_close(zoomed.pan(1e9).start(), 1_000.0);
        assert_close(zoomed.pan(-1e9).start(), 1_900.0);
        assert_eq!(zoomed.zoom(1e-9, 50.0).visible(), region(1_000, 2_000));
        assert_eq!(zoomed.jump(Span::Whole).visible(), region(1_000, 2_000));
        assert_close(part.show(region(0, 10)).start(), 1_000.0);
    }

    #[test]
    fn a_part_smaller_than_the_view_is_centered() {
        let part = Viewport::part(region(1_000, 1_002), 100.0);
        assert_close(part.to_px(1_001.0), 50.0);
        assert_eq!(part.visible(), region(1_000, 1_002));
    }

    #[test]
    fn tiny_contigs_are_centered() {
        let viewport = Viewport::new(2, 100.0);
        assert_close(viewport.scale(), 1.0 / MAX_PIXELS_PER_BASE);
        assert_close(viewport.to_px(1.0), 50.0);
        assert_eq!(viewport.visible(), region(0, 2));
    }
}

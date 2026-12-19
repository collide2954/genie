use std::f32::consts::TAU;

use iced::widget::canvas::{self, Frame, Geometry, LineCap, LineJoin, Path, Stroke, path::Arc};
use iced::{Color, Element, Length, Point, Radians, Rectangle, Renderer, Size, Theme, mouse};

use crate::theme::tokens;

const GRID: f32 = 24.0;
const STROKE: f32 = 1.75;
const DIM: f32 = 0.4;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Icon {
    Sun,
    Moon,
    Monitor,
    Minimize,
    Maximize,
    Close,
    Open,
    Camera,
    Gear,
    Save,
    Back,
    Forward,
    Bookmark,
    Span,
    Text,
    Arrow,
    Bracket,
    Feature,
    Trash,
    Link,
    Layers,
    More,
    Minus,
    Plus,
    Whole,
    /// Chromosomes side by side, longest first.
    Genome,
    Help,
    Down,
    /// The tracks panel, as lines with a dot before each.
    List,
    /// A track that shows.
    Eye,
    /// A hidden track.
    EyeOff,
    /// An arrow that goes back around a circle.
    Reset,
}

enum Shape {
    Line([f32; 2], [f32; 2]),
    Polyline(&'static [[f32; 2]]),
    Rect([f32; 2], [f32; 2], f32),
    Circle([f32; 2], f32),
    Arc([f32; 2], f32, f32, f32),
    Gear([f32; 2], f32, f32, u8),
}

const SPAN: &[Shape] = &[
    Shape::Polyline(&[[5.0, 4.0], [5.0, 20.0]]),
    Shape::Polyline(&[[19.0, 4.0], [19.0, 20.0]]),
    Shape::Polyline(&[[5.0, 12.0], [19.0, 12.0]]),
];
const TEXT: &[Shape] = &[
    Shape::Polyline(&[[5.0, 7.0], [5.0, 4.0], [19.0, 4.0], [19.0, 7.0]]),
    Shape::Polyline(&[[12.0, 4.0], [12.0, 20.0]]),
    Shape::Polyline(&[[9.0, 20.0], [15.0, 20.0]]),
];
const ARROW: &[Shape] = &[
    Shape::Polyline(&[[19.0, 19.0], [5.0, 5.0]]),
    Shape::Polyline(&[[5.0, 13.0], [5.0, 5.0], [13.0, 5.0]]),
];
const BRACKET: &[Shape] = &[Shape::Polyline(&[
    [3.0, 16.0],
    [3.0, 8.0],
    [21.0, 8.0],
    [21.0, 16.0],
])];
/// Two parts of a feature with a line between them.
const FEATURE: &[Shape] = &[
    Shape::Polyline(&[[2.0, 8.0], [9.0, 8.0], [9.0, 16.0], [2.0, 16.0], [2.0, 8.0]]),
    Shape::Polyline(&[[9.0, 12.0], [15.0, 12.0]]),
    Shape::Polyline(&[
        [15.0, 8.0],
        [22.0, 8.0],
        [22.0, 16.0],
        [15.0, 16.0],
        [15.0, 8.0],
    ]),
];
const TRASH: &[Shape] = &[
    Shape::Polyline(&[[4.0, 6.0], [20.0, 6.0]]),
    Shape::Polyline(&[[9.0, 6.0], [9.0, 3.0], [15.0, 3.0], [15.0, 6.0]]),
    Shape::Polyline(&[[6.0, 6.0], [7.0, 21.0], [17.0, 21.0], [18.0, 6.0]]),
];

impl Icon {
    fn shapes(self) -> &'static [Shape] {
        match self {
            Self::Sun => &[
                Shape::Circle([12.0, 12.0], 4.0),
                Shape::Line([12.0, 2.0], [12.0, 4.0]),
                Shape::Line([12.0, 20.0], [12.0, 22.0]),
                Shape::Line([2.0, 12.0], [4.0, 12.0]),
                Shape::Line([20.0, 12.0], [22.0, 12.0]),
                Shape::Line([4.93, 4.93], [6.34, 6.34]),
                Shape::Line([17.66, 17.66], [19.07, 19.07]),
                Shape::Line([4.93, 19.07], [6.34, 17.66]),
                Shape::Line([17.66, 6.34], [19.07, 4.93]),
            ],
            Self::Moon => &[
                Shape::Arc([12.0, 12.0], 9.0, 0.0, 270.0),
                Shape::Arc([16.5, 7.5], 6.364, 225.0, 45.0),
            ],
            Self::Monitor => &[
                Shape::Rect([2.0, 3.0], [22.0, 17.0], 2.0),
                Shape::Line([8.0, 21.0], [16.0, 21.0]),
                Shape::Line([12.0, 17.0], [12.0, 21.0]),
            ],
            Self::Minimize | Self::Minus => &[Shape::Line([5.0, 12.0], [19.0, 12.0])],
            Self::Maximize => &[Shape::Rect([5.0, 5.0], [19.0, 19.0], 1.5)],
            Self::Close => &[
                Shape::Line([6.0, 6.0], [18.0, 18.0]),
                Shape::Line([18.0, 6.0], [6.0, 18.0]),
            ],
            Self::Open => &[Shape::Polyline(&[
                [3.0, 6.0],
                [9.0, 6.0],
                [11.0, 8.0],
                [21.0, 8.0],
                [21.0, 18.0],
                [3.0, 18.0],
                [3.0, 6.0],
            ])],
            Self::Camera => &[
                Shape::Rect([2.0, 7.0], [22.0, 20.0], 2.0),
                Shape::Polyline(&[[8.0, 7.0], [9.5, 4.0], [14.5, 4.0], [16.0, 7.0]]),
                Shape::Circle([12.0, 13.5], 3.5),
            ],
            Self::Gear => &[
                Shape::Gear([12.0, 12.0], 7.0, 9.5, 8),
                Shape::Circle([12.0, 12.0], 2.75),
            ],
            Self::Save => &[
                Shape::Polyline(&[
                    [4.0, 4.0],
                    [16.5, 4.0],
                    [20.0, 7.5],
                    [20.0, 20.0],
                    [4.0, 20.0],
                    [4.0, 4.0],
                ]),
                Shape::Polyline(&[[8.0, 4.0], [8.0, 9.0], [15.0, 9.0], [15.0, 4.0]]),
                Shape::Polyline(&[[7.5, 20.0], [7.5, 14.0], [16.5, 14.0], [16.5, 20.0]]),
            ],
            Self::Back => &[Shape::Polyline(&[[15.0, 5.0], [8.0, 12.0], [15.0, 19.0]])],
            Self::Forward => &[Shape::Polyline(&[[9.0, 5.0], [16.0, 12.0], [9.0, 19.0]])],
            Self::Link => &[
                Shape::Rect([2.0, 8.0], [13.0, 16.0], 4.0),
                Shape::Rect([11.0, 8.0], [22.0, 16.0], 4.0),
            ],
            Self::Bookmark => &[Shape::Polyline(&[
                [6.0, 3.0],
                [18.0, 3.0],
                [18.0, 21.0],
                [12.0, 16.5],
                [6.0, 21.0],
                [6.0, 3.0],
            ])],
            Self::Span => SPAN,
            Self::Text => TEXT,
            Self::Arrow => ARROW,
            Self::Bracket => BRACKET,
            Self::Feature => FEATURE,
            Self::Trash => TRASH,
            Self::Layers => &[
                Shape::Polyline(&[
                    [12.0, 3.0],
                    [21.0, 8.0],
                    [12.0, 13.0],
                    [3.0, 8.0],
                    [12.0, 3.0],
                ]),
                Shape::Polyline(&[[3.0, 12.5], [12.0, 17.5], [21.0, 12.5]]),
                Shape::Polyline(&[[3.0, 16.5], [12.0, 21.5], [21.0, 16.5]]),
            ],
            Self::More => MORE,
            Self::Plus => PLUS,
            Self::Help => HELP,
            Self::Whole => WHOLE,
            Self::Genome => GENOME,
            Self::Down => &[Shape::Polyline(&[[6.0, 9.0], [12.0, 15.0], [18.0, 9.0]])],
            Self::List => LIST,
            Self::Eye => EYE,
            Self::EyeOff => EYE_OFF,
            Self::Reset => RESET,
        }
    }
}

const LIST: &[Shape] = &[
    Shape::Line([9.0, 6.0], [21.0, 6.0]),
    Shape::Line([9.0, 12.0], [21.0, 12.0]),
    Shape::Line([9.0, 18.0], [21.0, 18.0]),
    Shape::Circle([4.0, 6.0], 0.75),
    Shape::Circle([4.0, 12.0], 0.75),
    Shape::Circle([4.0, 18.0], 0.75),
];

/// The outline of an eye, as two curves from corner to corner.
const LIDS: Shape = Shape::Polyline(&[
    [2.0, 12.0],
    [5.0, 8.0],
    [8.5, 6.0],
    [12.0, 5.5],
    [15.5, 6.0],
    [19.0, 8.0],
    [22.0, 12.0],
    [19.0, 16.0],
    [15.5, 18.0],
    [12.0, 18.5],
    [8.5, 18.0],
    [5.0, 16.0],
    [2.0, 12.0],
]);

const EYE: &[Shape] = &[LIDS, Shape::Circle([12.0, 12.0], 3.0)];

const EYE_OFF: &[Shape] = &[
    LIDS,
    Shape::Circle([12.0, 12.0], 3.0),
    Shape::Line([3.0, 3.0], [21.0, 21.0]),
];

const RESET: &[Shape] = &[
    Shape::Arc([12.0, 12.0], 9.0, -135.0, 160.0),
    Shape::Line([5.64, 5.64], [2.0, 9.5]),
    Shape::Polyline(&[[2.0, 4.0], [2.0, 9.5], [7.5, 9.5]]),
];

const MORE: &[Shape] = &[
    Shape::Circle([5.0, 12.0], 1.0),
    Shape::Circle([12.0, 12.0], 1.0),
    Shape::Circle([19.0, 12.0], 1.0),
];

const PLUS: &[Shape] = &[
    Shape::Line([5.0, 12.0], [19.0, 12.0]),
    Shape::Line([12.0, 5.0], [12.0, 19.0]),
];

const HELP: &[Shape] = &[
    Shape::Circle([12.0, 12.0], 10.0),
    Shape::Arc([12.0, 9.5], 3.0, 180.0, 450.0),
    Shape::Line([12.0, 12.5], [12.0, 14.0]),
    Shape::Circle([12.0, 17.5], 0.5),
];

const WHOLE: &[Shape] = &[
    Shape::Line([3.0, 7.0], [3.0, 17.0]),
    Shape::Line([21.0, 7.0], [21.0, 17.0]),
    Shape::Line([6.0, 12.0], [18.0, 12.0]),
    Shape::Polyline(&[[9.0, 9.0], [6.0, 12.0], [9.0, 15.0]]),
    Shape::Polyline(&[[15.0, 9.0], [18.0, 12.0], [15.0, 15.0]]),
];

const GENOME: &[Shape] = &[
    Shape::Rect([3.0, 4.0], [6.0, 20.0], 1.5),
    Shape::Rect([8.5, 6.5], [11.5, 20.0], 1.5),
    Shape::Rect([14.0, 9.5], [17.0, 20.0], 1.5),
    Shape::Rect([19.5, 12.5], [22.0, 20.0], 1.25),
];

impl Shape {
    fn path(&self, origin: Point, scale: f32) -> Path {
        let point = |[x, y]: [f32; 2]| Point::new(origin.x + x * scale, origin.y + y * scale);
        match *self {
            Self::Line(from, to) => Path::line(point(from), point(to)),
            Self::Polyline(points) => Path::new(|builder| {
                if let Some((first, rest)) = points.split_first() {
                    builder.move_to(point(*first));
                    for next in rest {
                        builder.line_to(point(*next));
                    }
                }
            }),
            Self::Rect(min, max, radius) => Path::rounded_rectangle(
                point(min),
                Size::new((max[0] - min[0]) * scale, (max[1] - min[1]) * scale),
                (radius * scale).into(),
            ),
            Self::Circle(center, radius) => Path::circle(point(center), radius * scale),
            Self::Arc(center, radius, from, to) => Path::new(|builder| {
                builder.arc(Arc {
                    center: point(center),
                    radius: radius * scale,
                    start_angle: Radians(from.to_radians()),
                    end_angle: Radians(to.to_radians()),
                });
            }),
            Self::Gear(center, inner, outer, teeth) => Path::new(|builder| {
                let step = TAU / f32::from(teeth);
                for tooth in 0..teeth {
                    let angle = f32::from(tooth) * step;
                    let corners = [
                        (inner, angle - step * 0.3),
                        (outer, angle - step * 0.17),
                        (outer, angle + step * 0.17),
                        (inner, angle + step * 0.3),
                    ];
                    for (corner, (radius, theta)) in corners.into_iter().enumerate() {
                        let at = point([
                            center[0] + radius * theta.cos(),
                            center[1] + radius * theta.sin(),
                        ]);
                        if tooth == 0 && corner == 0 {
                            builder.move_to(at);
                        } else {
                            builder.line_to(at);
                        }
                    }
                }
                builder.close();
            }),
        }
    }
}

pub fn view<'a, Message: 'a>(icon: Icon, size: f32) -> Element<'a, Message> {
    draw(icon, size, false)
}

pub fn dim<'a, Message: 'a>(icon: Icon, size: f32) -> Element<'a, Message> {
    draw(icon, size, true)
}

fn draw<'a, Message: 'a>(icon: Icon, size: f32, dim: bool) -> Element<'a, Message> {
    canvas::Canvas::new(Program { icon, size, dim })
        .width(Length::Fill)
        .height(Length::Fill)
        .into()
}

struct Program {
    icon: Icon,
    size: f32,
    dim: bool,
}

impl<Message> canvas::Program<Message> for Program {
    type State = ();

    fn draw(
        &self,
        _state: &(),
        renderer: &Renderer,
        theme: &Theme,
        bounds: Rectangle,
        cursor: mouse::Cursor,
    ) -> Vec<Geometry> {
        let tokens = tokens(theme);
        let color = if self.dim {
            Color {
                a: DIM,
                ..tokens.muted
            }
        } else if cursor.is_over(bounds) {
            tokens.text
        } else {
            tokens.muted
        };
        let scale = self.size / GRID;
        let origin = Point::new(
            ((bounds.width - self.size) / 2.0).round(),
            ((bounds.height - self.size) / 2.0).round(),
        );
        let stroke = Stroke::default()
            .with_color(color)
            .with_width(STROKE * scale)
            .with_line_cap(LineCap::Round)
            .with_line_join(LineJoin::Round);
        let mut frame = Frame::new(renderer, bounds.size());
        for shape in self.icon.shapes() {
            frame.stroke(&shape.path(origin, scale), stroke);
        }
        vec![frame.into_geometry()]
    }
}

#[cfg(test)]
mod tests {
    use super::{Icon, Shape};

    const ICONS: [Icon; 29] = [
        Icon::Down,
        Icon::Help,
        Icon::More,
        Icon::Minus,
        Icon::Plus,
        Icon::Whole,
        Icon::Genome,
        Icon::Layers,
        Icon::Link,
        Icon::Bookmark,
        Icon::Span,
        Icon::Text,
        Icon::Arrow,
        Icon::Bracket,
        Icon::Feature,
        Icon::Trash,
        Icon::Back,
        Icon::Forward,
        Icon::Save,
        Icon::Sun,
        Icon::Moon,
        Icon::Monitor,
        Icon::Minimize,
        Icon::Maximize,
        Icon::Close,
        Icon::Open,
        Icon::Camera,
        Icon::Gear,
        Icon::Reset,
    ];

    fn bounds(shape: &Shape) -> [f32; 4] {
        match *shape {
            Shape::Line([x0, y0], [x1, y1]) => [x0.min(x1), y0.min(y1), x0.max(x1), y0.max(y1)],
            Shape::Polyline(points) => points.iter().fold(
                [f32::MAX, f32::MAX, f32::MIN, f32::MIN],
                |[left, top, right, bottom], [x, y]| {
                    [left.min(*x), top.min(*y), right.max(*x), bottom.max(*y)]
                },
            ),
            Shape::Rect([x0, y0], [x1, y1], _) => [x0, y0, x1, y1],
            Shape::Circle([x, y], radius)
            | Shape::Arc([x, y], radius, _, _)
            | Shape::Gear([x, y], _, radius, _) => [x - radius, y - radius, x + radius, y + radius],
        }
    }

    #[test]
    fn icons_fit_the_grid() {
        for icon in ICONS {
            assert!(!icon.shapes().is_empty(), "{icon:?}");
            for shape in icon.shapes() {
                let [left, top, right, bottom] = bounds(shape);
                assert!(
                    left >= 1.0 && top >= 1.0 && right <= 23.0 && bottom <= 23.0,
                    "{icon:?}"
                );
            }
        }
    }
}

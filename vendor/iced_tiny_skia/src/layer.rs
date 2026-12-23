use crate::Primitive;
use crate::core::alignment;
use crate::core::renderer::Quad;
use crate::core::text::Alignment;
use crate::core::{
    self, Background, Color, Point, Rectangle, Svg, Transformation,
};
use crate::engine;
use crate::graphics::damage;
use crate::graphics::layer;
use crate::graphics::text::{Editor, Paragraph, Text};
use crate::graphics::{self, Image};

use std::sync::Arc;

pub type Stack = layer::Stack<Layer>;

#[derive(Debug, Clone)]
pub struct Layer {
    pub bounds: Rectangle,
    pub quads: Vec<(Quad, Background)>,
    pub primitives: Vec<Item<Primitive>>,
    pub images: Vec<Image>,
    pub text: Vec<Item<Text>>,
}

impl Layer {
    pub fn draw_quad(
        &mut self,
        mut quad: Quad,
        background: Background,
        transformation: Transformation,
    ) {
        quad.bounds = quad.bounds * transformation;
        self.quads.push((quad, background));
    }

    pub fn draw_paragraph(
        &mut self,
        paragraph: &Paragraph,
        position: Point,
        color: Color,
        clip_bounds: Rectangle,
        transformation: Transformation,
    ) {
        let paragraph = Text::Paragraph {
            paragraph: paragraph.downgrade(),
            position,
            color,
            clip_bounds,
            transformation,
        };

        self.text.push(Item::Live(paragraph));
    }

    pub fn draw_editor(
        &mut self,
        editor: &Editor,
        position: Point,
        color: Color,
        clip_bounds: Rectangle,
        transformation: Transformation,
    ) {
        let editor = Text::Editor {
            editor: editor.downgrade(),
            position,
            color,
            clip_bounds,
            transformation,
        };

        self.text.push(Item::Live(editor));
    }

    pub fn draw_text(
        &mut self,
        text: core::Text,
        position: Point,
        color: Color,
        clip_bounds: Rectangle,
        transformation: Transformation,
    ) {
        let text = Text::Cached {
            content: text.content,
            bounds: Rectangle::new(position, text.bounds) * transformation,
            color,
            size: text.size * transformation.scale_factor(),
            line_height: text.line_height.to_absolute(text.size)
                * transformation.scale_factor(),
            font: text.font,
            align_x: text.align_x,
            align_y: text.align_y,
            shaping: text.shaping,
            clip_bounds: clip_bounds * transformation,
        };

        self.text.push(Item::Live(text));
    }

    pub fn draw_text_raw(
        &mut self,
        raw: graphics::text::Raw,
        transformation: Transformation,
    ) {
        let raw = Text::Raw {
            raw,
            transformation,
        };

        self.text.push(Item::Live(raw));
    }

    pub fn draw_text_group(
        &mut self,
        text: Vec<Text>,
        clip_bounds: Rectangle,
        transformation: Transformation,
    ) {
        self.text
            .push(Item::Group(text, clip_bounds, transformation));
    }

    pub fn draw_text_cache(
        &mut self,
        text: Arc<[Text]>,
        clip_bounds: Rectangle,
        transformation: Transformation,
    ) {
        self.text
            .push(Item::Cached(text, clip_bounds, transformation));
    }

    pub fn draw_image(&mut self, image: Image, transformation: Transformation) {
        match image {
            Image::Raster {
                image,
                bounds,
                clip_bounds,
            } => {
                self.draw_raster(image, bounds, clip_bounds, transformation);
            }
            Image::Vector {
                svg,
                bounds,
                clip_bounds,
            } => {
                self.draw_svg(svg, bounds, clip_bounds, transformation);
            }
        }
    }

    pub fn draw_raster(
        &mut self,
        image: core::Image,
        bounds: Rectangle,
        clip_bounds: Rectangle,
        transformation: Transformation,
    ) {
        let image = Image::Raster {
            image: core::Image {
                border_radius: image.border_radius
                    * transformation.scale_factor(),
                ..image
            },
            bounds: bounds * transformation,
            clip_bounds: clip_bounds * transformation,
        };

        self.images.push(image);
    }

    pub fn draw_svg(
        &mut self,
        svg: Svg,
        bounds: Rectangle,
        clip_bounds: Rectangle,
        transformation: Transformation,
    ) {
        let svg = Image::Vector {
            svg,
            bounds: bounds * transformation,
            clip_bounds: clip_bounds * transformation,
        };

        self.images.push(svg);
    }

    pub fn draw_primitive_group(
        &mut self,
        primitives: Vec<Primitive>,
        clip_bounds: Rectangle,
        transformation: Transformation,
    ) {
        self.primitives.push(Item::Group(
            primitives,
            clip_bounds * transformation,
            transformation,
        ));
    }

    pub fn draw_primitive_cache(
        &mut self,
        primitives: Arc<[Primitive]>,
        clip_bounds: Rectangle,
        transformation: Transformation,
    ) {
        self.primitives.push(Item::Cached(
            primitives,
            clip_bounds * transformation,
            transformation,
        ));
    }

    pub fn damage(previous: &Self, current: &Self) -> Vec<Rectangle> {
        if previous.bounds != current.bounds {
            return vec![previous.bounds, current.bounds];
        }

        let mut damage = damage::list(
            &previous.quads,
            &current.quads,
            |(quad, _)| {
                engine::drawn_bounds(quad)
                    .expand(1.0)
                    .intersection(&current.bounds)
                    .into_iter()
                    .collect()
            },
            |(quad_a, background_a), (quad_b, background_b)| {
                quad_a == quad_b && background_a == background_b
            },
        );

        let text_bounds = |item: &Item<Text>| -> Vec<Rectangle> {
            item.as_slice()
                .iter()
                .filter_map(drawn_bounds)
                .map(|bounds| bounds * item.transformation())
                .collect()
        };

        let text = damage::diff(
            &previous.text,
            &current.text,
            text_bounds,
            |text_a, text_b| {
                if text_a.transformation() != text_b.transformation() {
                    return [text_bounds(text_a), text_bounds(text_b)].concat();
                }

                damage::list(
                    text_a.as_slice(),
                    text_b.as_slice(),
                    |text| {
                        drawn_bounds(text)
                            .into_iter()
                            .map(|bounds| bounds * text_a.transformation())
                            .collect()
                    },
                    |text_a, text_b| text_a == text_b,
                )
            },
        );

        let primitive_bounds = |item: &Item<Primitive>| match item {
            Item::Live(primitive) => vec![primitive.visible_bounds()],
            Item::Group(primitives, bounds, transformation) => primitives
                .iter()
                .filter_map(|primitive| {
                    drawn_in(primitive, *bounds, *transformation)
                })
                .collect(),
            Item::Cached(_primitives, bounds, _transformation) => {
                vec![*bounds]
            }
        };

        let primitives = damage::diff(
            &previous.primitives,
            &current.primitives,
            primitive_bounds,
            |item_a, item_b| match (item_a, item_b) {
                (
                    Item::Cached(cache_a, bounds_a, transformation_a),
                    Item::Cached(cache_b, bounds_b, transformation_b),
                ) if Arc::ptr_eq(cache_a, cache_b)
                    && bounds_a == bounds_b
                    && transformation_a == transformation_b =>
                {
                    vec![]
                }
                // Only the primitives that changed need a new drawing
                (
                    Item::Group(group_a, bounds_a, transformation_a),
                    Item::Group(group_b, bounds_b, transformation_b),
                ) if bounds_a == bounds_b
                    && transformation_a == transformation_b =>
                {
                    damage::list(
                        group_a,
                        group_b,
                        |primitive| {
                            drawn_in(primitive, *bounds_a, *transformation_a)
                                .into_iter()
                                .collect()
                        },
                        Primitive::eq,
                    )
                }
                _ => [primitive_bounds(item_a), primitive_bounds(item_b)]
                    .concat(),
            },
        );

        let images = damage::list(
            &previous.images,
            &current.images,
            |image| vec![image.bounds().expand(1.0)],
            Image::eq,
        );

        damage.extend(text);
        damage.extend(primitives);
        damage.extend(images);
        damage
    }
}

/// The bounds of a primitive of a group on the screen, with the pixels at its
/// edges.
fn drawn_in(
    primitive: &Primitive,
    group_bounds: Rectangle,
    transformation: Transformation,
) -> Option<Rectangle> {
    (primitive.visible_bounds() * transformation)
        .expand(1.0)
        .intersection(&group_bounds)
}

/// The parts of a window that changed between two pictures of it. All that is
/// in a part is drawn again, so two parts become one when that is not much
/// larger than the two.
pub fn changed_parts(
    previous: &[Layer],
    current: &[Layer],
    window: Rectangle,
) -> Vec<Rectangle> {
    let changed = damage::diff(
        previous,
        current,
        |layer| vec![layer.bounds],
        Layer::damage,
    );

    // The cost of one more part, as an area
    const PART: f32 = 20_000.0;

    let mut parts: Vec<Rectangle> = Vec::new();

    for region in changed {
        let Some(mut region) = region.intersection(&window) else {
            continue;
        };

        while let Some(near) = parts.iter().position(|part| {
            part.union(&region).area() <= part.area() + region.area() + PART
        }) {
            region = region.union(&parts.swap_remove(near));
        }

        parts.push(region);
    }

    parts
}

/// The bounds of a text on the screen. Those of a cached text start at its
/// position, and the text can be on each side of it.
fn drawn_bounds(text: &Text) -> Option<Rectangle> {
    let Text::Cached {
        bounds,
        align_x,
        align_y,
        clip_bounds,
        ..
    } = text
    else {
        return text.visible_bounds();
    };

    let x = match align_x {
        Alignment::Default | Alignment::Left | Alignment::Justified => bounds.x,
        Alignment::Center => bounds.x - bounds.width / 2.0,
        Alignment::Right => bounds.x - bounds.width,
    };

    let y = match align_y {
        alignment::Vertical::Top => bounds.y,
        alignment::Vertical::Center => bounds.y - bounds.height / 2.0,
        alignment::Vertical::Bottom => bounds.y - bounds.height,
    };

    Rectangle { x, y, ..*bounds }.intersection(clip_bounds)
}

impl Default for Layer {
    fn default() -> Self {
        Self {
            bounds: Rectangle::INFINITE,
            quads: Vec::new(),
            primitives: Vec::new(),
            text: Vec::new(),
            images: Vec::new(),
        }
    }
}

impl graphics::Layer for Layer {
    fn with_bounds(bounds: Rectangle) -> Self {
        Self {
            bounds,
            ..Self::default()
        }
    }

    fn bounds(&self) -> Rectangle {
        self.bounds
    }

    fn flush(&mut self) {}

    fn resize(&mut self, bounds: Rectangle) {
        self.bounds = bounds;
    }

    fn reset(&mut self) {
        self.bounds = Rectangle::INFINITE;

        self.quads.clear();
        self.primitives.clear();
        self.text.clear();
        self.images.clear();
    }

    fn start(&self) -> usize {
        if !self.quads.is_empty() {
            return 1;
        }

        if !self.primitives.is_empty() {
            return 2;
        }

        if !self.images.is_empty() {
            return 3;
        }

        if !self.text.is_empty() {
            return 4;
        }

        usize::MAX
    }

    fn end(&self) -> usize {
        if !self.text.is_empty() {
            return 4;
        }

        if !self.images.is_empty() {
            return 3;
        }

        if !self.primitives.is_empty() {
            return 2;
        }

        if !self.quads.is_empty() {
            return 1;
        }

        0
    }

    fn merge(&mut self, layer: &mut Self) {
        self.quads.append(&mut layer.quads);
        self.primitives.append(&mut layer.primitives);
        self.text.append(&mut layer.text);
        self.images.append(&mut layer.images);
    }
}

#[derive(Debug, Clone)]
pub enum Item<T> {
    Live(T),
    Group(Vec<T>, Rectangle, Transformation),
    Cached(Arc<[T]>, Rectangle, Transformation),
}

impl<T> Item<T> {
    pub fn transformation(&self) -> Transformation {
        match self {
            Item::Live(_) => Transformation::IDENTITY,
            Item::Group(_, _, transformation)
            | Item::Cached(_, _, transformation) => *transformation,
        }
    }

    pub fn clip_bounds(&self) -> Rectangle {
        match self {
            Item::Live(_) => Rectangle::INFINITE,
            Item::Group(_, clip_bounds, _)
            | Item::Cached(_, clip_bounds, _) => *clip_bounds,
        }
    }

    pub fn as_slice(&self) -> &[T] {
        match self {
            Item::Live(item) => std::slice::from_ref(item),
            Item::Group(group, _, _) => group.as_slice(),
            Item::Cached(cache, _, _) => cache,
        }
    }
}

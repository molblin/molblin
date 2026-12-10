//! Serialize a headless vector scene as a standalone SVG 1.1 image.

use std::fmt::Write;

use super::scene::{SceneLayer, ScenePrimitive, SceneText, StrokeStyle, TextAnchor, VectorScene};
use crate::{ColorRgba, PointPt, Vec2Pt};

// SVG user units map 1:1 onto typographic points through the viewport.
fn number(value: f64) -> String {
    if value == 0.0 {
        return "0".into();
    }
    if value.abs() < 1e-8 {
        return format!("{value:e}");
    }
    let digits = format!("{value:.8}");
    digits.trim_end_matches('0').trim_end_matches('.').into()
}

fn xml_char(ch: char) -> bool {
    matches!(ch, '\t' | '\n' | '\r' | '\u{20}'..='\u{d7ff}' | '\u{e000}'..='\u{fffd}' | '\u{10000}'..='\u{10ffff}')
}

fn escape(out: &mut String, text: &str, attribute: bool) {
    for ch in text.chars() {
        match ch {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' if attribute => out.push_str("&quot;"),
            '\'' if attribute => out.push_str("&apos;"),
            '\r' => out.push_str("&#13;"),
            '\n' if attribute => out.push_str("&#10;"),
            '\t' if attribute => out.push_str("&#9;"),
            ch if xml_char(ch) => out.push(ch),
            _ => out.push('\u{fffd}'),
        }
    }
}

fn paint(out: &mut String, property: &str, color: Option<ColorRgba>) {
    if let Some(ColorRgba { r, g, b, a }) = color {
        write!(out, " {property}=\"#{r:02x}{g:02x}{b:02x}\"").unwrap();
        if a < 255 {
            write!(
                out,
                " {property}-opacity=\"{}\"",
                number(f64::from(a) / 255.)
            )
            .unwrap();
        }
    } else {
        write!(out, " {property}=\"none\"").unwrap();
    }
}

fn stroke(out: &mut String, style: &StrokeStyle) {
    paint(out, "stroke", Some(style.color));
    write!(out, " stroke-width=\"{}\"", number(style.width_pt)).unwrap();
    out.push_str(" stroke-linecap=\"round\" stroke-linejoin=\"round\"");
    if let Some(dash) = &style.dash {
        write!(
            out,
            " stroke-dasharray=\"{} {}\"",
            number(dash.dash_pt),
            number(dash.gap_pt)
        )
        .unwrap();
    }
}

fn shape_style(out: &mut String, outline: Option<&StrokeStyle>, fill: Option<ColorRgba>) {
    paint(out, "fill", fill);
    if let Some(style) = outline {
        stroke(out, style);
    }
}

fn point_attrs(out: &mut String, point: PointPt, x: &str, y: &str) {
    write!(
        out,
        " {x}=\"{}\" {y}=\"{}\"",
        number(point.x),
        number(point.y)
    )
    .unwrap();
}

fn points_attr(out: &mut String, points: &[PointPt]) {
    out.push_str(" points=\"");
    for (index, pt) in points.iter().enumerate() {
        if index != 0 {
            out.push(' ');
        }
        write!(out, "{},{}", number(pt.x), number(pt.y)).unwrap();
    }
    out.push('"');
}

fn text_element(out: &mut String, text: &SceneText) {
    out.push_str("<text");
    point_attrs(out, text.origin, "x", "y");
    let anchor = match text.anchor {
        TextAnchor::Start => "start",
        TextAnchor::Middle => "middle",
        TextAnchor::End => "end",
    };
    write!(out, " text-anchor=\"{anchor}\" xml:space=\"preserve\">").unwrap();
    let mut previous_dy = 0.0;
    for span in &text.spans {
        out.push_str("<tspan font-family=\"");
        escape(out, &span.font_family, true);
        write!(out, "\" font-size=\"{}\"", number(span.font_size_pt)).unwrap();
        // Keep horizontal layout consistent with the scene when a viewer
        // substitutes a font with different advances.
        let width = super::scene::advance(span);
        if width > 0.0 {
            write!(
                out,
                " textLength=\"{}\" lengthAdjust=\"spacingAndGlyphs\"",
                number(width)
            )
            .unwrap();
        }
        if span.bold {
            out.push_str(" font-weight=\"bold\"");
        }
        if span.italic {
            out.push_str(" font-style=\"italic\"");
        }
        if span.underline {
            out.push_str(" text-decoration=\"underline\"");
        }
        // SVG accumulates dy across tspans. The scene stores offsets from the original baseline.
        if span.dy_pt != previous_dy {
            write!(out, " dy=\"{}\"", number(span.dy_pt - previous_dy)).unwrap();
        }
        previous_dy = span.dy_pt;
        paint(out, "fill", Some(span.color));
        out.push('>');
        escape(out, &span.text, false);
        out.push_str("</tspan>");
    }
    out.push_str("</text>\n");
}

fn primitive(out: &mut String, item: &ScenePrimitive) {
    match item {
        ScenePrimitive::Line {
            from,
            to,
            stroke: style,
        } => {
            out.push_str("<line");
            point_attrs(out, *from, "x1", "y1");
            point_attrs(out, *to, "x2", "y2");
            stroke(out, style);
        }
        ScenePrimitive::Polyline {
            points,
            closed,
            stroke,
            fill,
        } => {
            out.push_str(if *closed { "<polygon" } else { "<polyline" });
            points_attr(out, points);
            shape_style(out, Some(stroke), *fill);
        }
        ScenePrimitive::Polygon {
            points,
            fill,
            stroke,
        } => {
            out.push_str("<polygon");
            points_attr(out, points);
            shape_style(out, stroke.as_ref(), Some(*fill));
        }
        ScenePrimitive::Circle {
            center,
            radius_pt,
            fill,
            stroke,
        } => {
            out.push_str("<circle");
            point_attrs(out, *center, "cx", "cy");
            write!(out, " r=\"{}\"", number(*radius_pt)).unwrap();
            shape_style(out, stroke.as_ref(), *fill);
        }
        ScenePrimitive::Ellipse {
            center,
            radius_x_pt,
            radius_y_pt,
            fill,
            stroke,
        } => {
            out.push_str("<ellipse");
            point_attrs(out, *center, "cx", "cy");
            write!(
                out,
                " rx=\"{}\" ry=\"{}\"",
                number(*radius_x_pt),
                number(*radius_y_pt)
            )
            .unwrap();
            shape_style(out, stroke.as_ref(), *fill);
        }
        ScenePrimitive::Arc {
            center,
            radius_pt,
            start_angle_rad,
            end_angle_rad,
            stroke,
        } => {
            let angle = end_angle_rad - start_angle_rad;
            if angle.abs() >= std::f64::consts::TAU - 1e-12 {
                out.push_str("<circle");
                point_attrs(out, *center, "cx", "cy");
                write!(out, " r=\"{}\"", number(*radius_pt)).unwrap();
            } else {
                let start = *center + Vec2Pt::from_angle(*start_angle_rad) * *radius_pt;
                let end = *center + Vec2Pt::from_angle(*end_angle_rad) * *radius_pt;
                let radius = number(*radius_pt);
                write!(
                    out,
                    "<path d=\"M {} {} A {radius} {radius} 0 {} {} {} {}\"",
                    number(start.x),
                    number(start.y),
                    u8::from(angle.abs() > std::f64::consts::PI),
                    u8::from(angle > 0.),
                    number(end.x),
                    number(end.y)
                )
                .unwrap();
            }
            shape_style(out, Some(stroke), None);
        }
        ScenePrimitive::Rect {
            origin,
            width_pt,
            height_pt,
            corner_radius_pt,
            fill,
            stroke,
        } => {
            out.push_str("<rect");
            point_attrs(out, *origin, "x", "y");
            write!(
                out,
                " width=\"{}\" height=\"{}\" rx=\"{}\"",
                number(*width_pt),
                number(*height_pt),
                number(*corner_radius_pt)
            )
            .unwrap();
            shape_style(out, stroke.as_ref(), *fill);
        }
        ScenePrimitive::Rotated {
            origin,
            angle_rad,
            primitive: child,
        } => {
            writeln!(
                out,
                "<g transform=\"rotate({} {} {})\">",
                number(angle_rad.to_degrees()),
                number(origin.x),
                number(origin.y)
            )
            .unwrap();
            primitive(out, child);
            out.push_str("</g>\n");
            return;
        }
        ScenePrimitive::Text(text) => return text_element(out, text),
    }
    out.push_str("/>\n");
}

/// Serialize scene layers in paint order, preserving the physical size in points.
pub fn render_scene_to_svg(scene: &VectorScene) -> String {
    let width = number(scene.width_pt);
    let height = number(scene.height_pt);
    let mut out = format!(
        "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n<svg xmlns=\"http://www.w3.org/2000/svg\" version=\"1.1\" width=\"{width}pt\" height=\"{height}pt\" viewBox=\"0 0 {width} {height}\">\n"
    );
    if let Some(background) = scene.background {
        write!(out, "<rect width=\"{width}\" height=\"{height}\"").unwrap();
        paint(&mut out, "fill", Some(background));
        out.push_str("/>\n");
    }
    for (layer, items) in &scene.layers {
        if items.is_empty() {
            continue;
        }
        let id = match layer {
            SceneLayer::Bonds => "bonds",
            SceneLayer::MultiCenterBonds => "multi-center-bonds",
            SceneLayer::Atoms => "atoms",
            SceneLayer::Badges => "badges",
            SceneLayer::Highlights => "highlights",
        };
        writeln!(out, "<g id=\"{id}\">").unwrap();
        for item in items {
            primitive(&mut out, item);
        }
        out.push_str("</g>\n");
    }
    out.push_str("</svg>\n");
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{DepictOptions, DepictTheme, Molecule, StylePreset};
    use std::collections::BTreeSet;

    #[test]
    fn each_journal_renders_deterministically_at_its_publication_metrics() {
        // FR-5.1.1.1, FR-5.1.2.1, FR-6.3.1.1
        let molecule = Molecule::from_smiles("CCO").unwrap();
        let mut dimensions = BTreeSet::new();
        for preset in StylePreset::ALL {
            let options = DepictOptions {
                style: preset.style_sheet().clone(),
                ..Default::default()
            };
            let scene = molecule.to_scene(&options).unwrap();
            let svg = render_scene_to_svg(&scene);
            assert_eq!(molecule.to_svg_with(&options).unwrap(), svg);
            let width = number(scene.width_pt);
            let height = number(scene.height_pt);
            assert!(svg.contains("<svg xmlns=\"http://www.w3.org/2000/svg\" version=\"1.1\""));
            assert!(svg.contains(&format!(
                "width=\"{width}pt\" height=\"{height}pt\" viewBox=\"0 0 {width} {height}\""
            )));
            assert!(svg.contains(&format!("stroke-width=\"{}\"", options.style.line_width_pt)));
            assert!(svg.contains("textLength="));
            assert!(svg.trim_end().ends_with("</svg>"));
            assert!(!svg.contains("molframe"));
            assert!(!svg.contains("<metadata"));
            assert!(dimensions.insert((width, height)), "{preset}");
        }
    }

    #[test]
    fn themes_set_background_and_foreground_paints() {
        let molecule = Molecule::from_smiles("CC").unwrap();
        let light = molecule.to_svg().unwrap();
        assert!(!light.contains("<rect"));
        assert!(light.contains("stroke=\"#000000\""));

        let render = |theme| {
            molecule
                .to_svg_with(&DepictOptions {
                    theme,
                    ..Default::default()
                })
                .unwrap()
        };
        let dark = render(DepictTheme::Dark);
        assert!(dark.contains("<rect"));
        assert!(dark.contains("fill=\"#181a1f\""));
        assert!(dark.contains("stroke=\"#eceff4\""));

        let custom = render(DepictTheme::Custom {
            background: Some(ColorRgba::rgba(1, 2, 3, 51)),
            foreground: ColorRgba::rgba(16, 32, 48, 153),
        });
        assert!(custom.contains("fill=\"#010203\" fill-opacity=\"0.2\""));
        assert!(custom.contains("stroke=\"#102030\" stroke-opacity=\"0.6\""));
    }

    #[test]
    fn text_escapes_content_and_attribute_values() {
        use crate::{RectPt, SceneTextSpan, VerticalScript};
        let mut svg = String::new();
        text_element(
            &mut svg,
            &SceneText {
                origin: PointPt::ZERO,
                anchor: TextAnchor::Start,
                spans: vec![SceneTextSpan {
                    text: "X<&>\u{0000}".into(),
                    font_family: "\"A&B'\"".into(),
                    font_size_pt: 10.,
                    color: ColorRgba::rgb(0, 0, 0),
                    bold: false,
                    italic: false,
                    underline: false,
                    script: VerticalScript::Normal,
                    dy_pt: 0.,
                }],
                bounds: RectPt::from_point(PointPt::ZERO),
            },
        );
        assert!(svg.contains("X&lt;&amp;&gt;\u{fffd}</tspan>"));
        assert!(svg.contains("font-family=\"&quot;A&amp;B&apos;&quot;\""));
    }
}

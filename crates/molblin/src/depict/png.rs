//! Pure-Rust PNG export of the same vector scenes used for SVG.

use std::sync::{Arc, OnceLock};

use super::{
    DepictOptions, GridCell, GridOptions, VectorScene, render_grid_scene, render_molecule_scene,
    render_reaction_scene, render_scene_to_svg,
};
use crate::{ChemError, ChemResult, ColorRgba, Molecule, Reaction};
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct PngOptions {
    pub dpi: u32,
    pub width_px: Option<u32>,
    pub height_px: Option<u32>,
    pub transparent: bool,
}

impl Default for PngOptions {
    fn default() -> Self {
        Self {
            dpi: 300,
            width_px: None,
            height_px: None,
            transparent: false,
        }
    }
}

fn invalid(message: impl std::fmt::Display) -> ChemError {
    ChemError::ValidationFailed {
        message: message.to_string(),
    }
}

impl PngOptions {
    pub fn validate(&self) -> ChemResult<()> {
        if self.dpi == 0 {
            return Err(invalid("PNG DPI must be positive"));
        }
        if [self.width_px, self.height_px]
            .into_iter()
            .flatten()
            .any(|side| !(1..=16_384).contains(&side))
        {
            return Err(invalid("PNG sides must be between 1 and 16384 pixels"));
        }
        Ok(())
    }

    fn dimensions(&self, scene: &VectorScene) -> ChemResult<(u32, u32)> {
        let (w, h) = (scene.width_pt, scene.height_pt);
        if !w.is_finite() || !h.is_finite() || w < 0. || h < 0. {
            return Err(invalid("invalid PNG scene dimensions"));
        }
        let (width, height) = match (self.width_px, self.height_px) {
            (Some(x), Some(y)) => (f64::from(x), f64::from(y)),
            (Some(x), None) => (f64::from(x), (f64::from(x) * h / w).round().max(1.)),
            (None, Some(y)) => ((f64::from(y) * w / h).round().max(1.), f64::from(y)),
            (None, None) => {
                let pixels = |pt: f64| (pt * f64::from(self.dpi) / 72.).ceil().max(1.);
                (pixels(w), pixels(h))
            }
        };
        if width > 16384. || height > 16384. {
            return Err(invalid("PNG side exceeds 16384 pixels"));
        }
        Ok((width as u32, height as u32))
    }
}

fn font_database() -> Arc<fontdb::Database> {
    static FONTS: OnceLock<Arc<fontdb::Database>> = OnceLock::new();
    FONTS
        .get_or_init(|| {
            let mut db = fontdb::Database::new();
            db.load_system_fonts();
            Arc::new(db)
        })
        .clone()
}

pub fn render_scene_to_png(scene: &VectorScene, options: &PngOptions) -> ChemResult<Vec<u8>> {
    options.validate()?;
    let (width, height) = options.dimensions(scene)?;
    let mut pixmap = tiny_skia::Pixmap::new(width, height)
        .ok_or_else(|| invalid("cannot allocate PNG canvas"))?;
    if !options.transparent {
        let ColorRgba { r, g, b, a } = scene.background.unwrap_or(ColorRgba::rgb(255, 255, 255));
        pixmap.fill(tiny_skia::Color::from_rgba8(r, g, b, a));
    }
    if scene.width_pt > 0. && scene.height_pt > 0. {
        let mut scene_for_svg = scene.clone();
        scene_for_svg.background = None;
        let svg = render_scene_to_svg(&scene_for_svg);
        let svg_options = usvg::Options {
            dpi: 72.,
            fontdb: font_database(),
            ..Default::default()
        };
        let tree = usvg::Tree::from_str(&svg, &svg_options).map_err(invalid)?;
        let size = tree.size();
        let scale = (width as f32 / size.width()).min(height as f32 / size.height());
        let dx = (width as f32 - size.width() * scale) * 0.5;
        let dy = (height as f32 - size.height() * scale) * 0.5;
        let transform = tiny_skia::Transform::from_row(scale, 0., 0., scale, dx, dy);
        resvg::render(&tree, transform, &mut pixmap.as_mut());
    }
    let mut bytes = Vec::new();
    let mut encoder = ::png::Encoder::new(&mut bytes, width, height);
    encoder.set_color(::png::ColorType::Rgba);
    encoder.set_depth(::png::BitDepth::Eight);
    let ppm = (f64::from(options.dpi) / 0.0254).round() as u32;
    encoder.set_pixel_dims(Some(::png::PixelDimensions {
        xppu: ppm,
        yppu: ppm,
        unit: ::png::Unit::Meter,
    }));
    let mut writer = encoder.write_header().map_err(invalid)?;
    writer
        .write_image_data(&pixmap.take_demultiplied())
        .map_err(invalid)?;
    writer.finish().map_err(invalid)?;
    Ok(bytes)
}

pub fn render_molecule_png(
    molecule: &Molecule,
    depict: &DepictOptions,
    png: &PngOptions,
) -> ChemResult<Vec<u8>> {
    render_scene_to_png(&render_molecule_scene(molecule, depict)?, png)
}

pub fn render_reaction_png(
    reaction: &Reaction,
    depict: &DepictOptions,
    png: &PngOptions,
) -> ChemResult<Vec<u8>> {
    render_scene_to_png(&render_reaction_scene(reaction, depict)?, png)
}

pub fn render_grid_png(
    cells: &[GridCell<'_>],
    grid: &GridOptions,
    png: &PngOptions,
) -> ChemResult<Vec<u8>> {
    render_scene_to_png(&render_grid_scene(cells, grid)?, png)
}

#[cfg(test)]
mod tests {
    use std::io::Cursor;

    use super::*;
    use crate::{DepictTheme, PointPt, SceneLayer, ScenePrimitive};

    fn decode(data: &[u8]) -> (::png::OutputInfo, ::png::PixelDimensions, Vec<u8>) {
        assert_eq!(&data[..8], b"\x89PNG\r\n\x1a\n");
        let mut reader = ::png::Decoder::new(Cursor::new(data)).read_info().unwrap();
        let dims = reader.info().pixel_dims.unwrap();
        let mut pixels = vec![0; reader.output_buffer_size().unwrap()];
        let info = reader.next_frame(&mut pixels).unwrap();
        assert_eq!(info.color_type, ::png::ColorType::Rgba);
        assert_eq!(info.bit_depth, ::png::BitDepth::Eight);
        (info, dims, pixels)
    }

    #[test]
    fn dpi_aspect_ratio_and_centered_letterboxing() -> ChemResult<()> {
        let mut scene = render_grid_scene(&[], &GridOptions::default())?;
        scene.width_pt = 72.;
        scene.height_pt = 36.;
        scene.layers[SceneLayer::Highlights as usize]
            .1
            .push(ScenePrimitive::Rect {
                origin: PointPt::ZERO,
                width_pt: 72.,
                height_pt: 36.,
                corner_radius_pt: 0.,
                fill: Some(ColorRgba {
                    r: 200,
                    g: 100,
                    b: 50,
                    a: 128,
                }),
                stroke: None,
            });
        for (width_px, height_px, w, h) in [
            (None, None, 301, 151),
            (Some(101), None, 101, 51),
            (None, Some(25), 50, 25),
            (Some(100), Some(100), 100, 100),
        ] {
            let png = PngOptions {
                dpi: 301,
                width_px,
                height_px,
                transparent: true,
            };
            let (info, dims, pixels) = decode(&render_scene_to_png(&scene, &png)?);
            assert_eq!((info.width, info.height), (w, h));
            assert_eq!(
                (dims.xppu, dims.yppu, dims.unit),
                (11850, 11850, ::png::Unit::Meter)
            );
            if w == h {
                let middle = |row: u32| ((row * w + w / 2) * 4) as usize;
                for y in [0, 24, 75, 99] {
                    assert_eq!(pixels[middle(y) + 3], 0);
                }
                for y in [25, 50, 74] {
                    let p = &pixels[middle(y)..middle(y) + 4];
                    assert!(
                        p[0].abs_diff(200) <= 1
                            && p[1].abs_diff(100) <= 1
                            && p[2].abs_diff(50) <= 1
                    );
                    assert_eq!(p[3], 128);
                }
            }
        }
        Ok(())
    }

    #[test]
    fn molecule_reaction_and_grid_export_with_backgrounds() -> ChemResult<()> {
        let m = Molecule::from_smiles("CO")?;
        let r = Reaction::from_smiles("C>>CO")?;
        for data in [
            m.to_png()?,
            r.to_png()?,
            render_grid_png(
                &[GridCell::new(&m).with_caption("CO")],
                &Default::default(),
                &Default::default(),
            )?,
        ] {
            let (_, _, pixels) = decode(&data);
            assert_eq!(&pixels[..4], &[255; 4]);
            assert!(pixels.as_chunks::<4>().0.iter().any(|p| p[0] < 128));
        }
        let depict = DepictOptions {
            theme: DepictTheme::Dark,
            ..Default::default()
        };
        for (transparent, corner) in [(false, [24, 26, 31, 255]), (true, [0, 0, 0, 0])] {
            let opts = PngOptions {
                transparent,
                ..Default::default()
            };
            let (_, _, pixels) = decode(&m.to_png_with(&depict, &opts)?);
            assert_eq!(pixels[..4], corner);
        }
        Ok(())
    }

    #[test]
    fn rejects_invalid_or_oversized_requested_and_derived_dimensions() -> ChemResult<()> {
        let mut scene = render_grid_scene(&[], &Default::default())?;
        scene.width_pt = 200.;
        scene.height_pt = 1.;
        for o in [
            PngOptions {
                dpi: 0,
                ..Default::default()
            },
            PngOptions {
                width_px: Some(0),
                ..Default::default()
            },
            PngOptions {
                height_px: Some(16385),
                ..Default::default()
            },
            PngOptions {
                height_px: Some(100),
                ..Default::default()
            },
            PngOptions {
                dpi: 10000,
                ..Default::default()
            },
        ] {
            assert!(matches!(
                render_scene_to_png(&scene, &o),
                Err(ChemError::ValidationFailed { .. })
            ));
        }
        Ok(())
    }
}

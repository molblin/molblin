//! Uniform, row-major grids of molecule depictions.

use super::*;

#[derive(Debug, Clone)]
pub struct GridCell<'a> {
    pub molecule: &'a Molecule,
    pub caption: Option<String>,
    pub highlights: Option<HighlightSpec>,
}

impl<'a> GridCell<'a> {
    pub fn new(molecule: &'a Molecule) -> Self {
        Self {
            molecule,
            caption: None,
            highlights: None,
        }
    }

    pub fn with_caption(mut self, caption: impl Into<String>) -> Self {
        self.caption = Some(caption.into());
        self
    }

    pub fn with_highlights(mut self, highlights: HighlightSpec) -> Self {
        self.highlights = Some(highlights);
        self
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct GridOptions {
    pub columns: usize,
    pub cell_width_pt: Option<f64>,
    pub cell_height_pt: Option<f64>,
    pub cell_padding_pt: f64,
    pub gutter_pt: f64,
    pub caption_gap_pt: f64,
    pub show_cell_borders: bool,
    pub border_color: Option<ColorRgba>,
    pub depict: DepictOptions,
}

impl Default for GridOptions {
    fn default() -> Self {
        Self {
            columns: 4,
            cell_width_pt: None,
            cell_height_pt: None,
            cell_padding_pt: 6.,
            gutter_pt: 8.,
            caption_gap_pt: 4.,
            show_cell_borders: false,
            border_color: None,
            depict: DepictOptions::default(),
        }
    }
}

fn invalid(message: &str) -> ChemError {
    ChemError::ValidationFailed {
        message: message.into(),
    }
}

impl GridOptions {
    pub fn validate(&self) -> ChemResult<()> {
        self.depict.validate()?;
        if self.columns == 0 {
            return Err(invalid("a grid requires at least one column"));
        }
        if [self.cell_width_pt, self.cell_height_pt]
            .into_iter()
            .flatten()
            .any(|n| !n.is_finite() || n <= 0.)
        {
            return Err(invalid("fixed grid dimensions must be finite and positive"));
        }
        if [self.cell_padding_pt, self.gutter_pt, self.caption_gap_pt]
            .into_iter()
            .any(|n| !n.is_finite() || n < 0.)
        {
            return Err(invalid("grid spacing must be finite and nonnegative"));
        }
        Ok(())
    }
}

struct Tile {
    participant: Participant,
    caption: Vec<SceneText>,
    caption_space: f64,
}

fn fit(scene: &mut VectorScene, width: f64, height: f64) {
    let factor = (width / scene.width_pt).min(height / scene.height_pt);
    if factor < 1. {
        for primitive in scene.layers.iter_mut().flat_map(|(_, items)| items) {
            primitive.scale(factor);
        }
        for rect in scene.atom_label_boxes.values_mut() {
            rect.min = (rect.min.to_vec2() * factor).to_point();
            rect.max = (rect.max.to_vec2() * factor).to_point();
        }
        scene.width_pt *= factor;
        scene.height_pt *= factor;
    }
}

pub fn render_grid_scene(cells: &[GridCell<'_>], options: &GridOptions) -> ChemResult<VectorScene> {
    options.validate()?;
    let font = &options.depict.style.caption_font;
    let theme = options.depict.theme;
    let line_height = font.size_pt * 1.25;
    let pad = options.cell_padding_pt;
    let mut tiles = Vec::with_capacity(cells.len());
    let mut atom_offset = 0;
    let (mut auto_width, mut auto_height) = (0_f64, 0_f64);
    let mut depict = options.depict.clone();
    depict.padding_pt = 0.;
    for cell in cells {
        depict.highlights.clone_from(
            cell.highlights
                .as_ref()
                .unwrap_or(&options.depict.highlights),
        );
        let scene = render_molecule_scene(cell.molecule, &depict)?;
        let caption: Vec<_> = cell
            .caption
            .as_deref()
            .unwrap_or_default()
            .lines()
            .map(|line| {
                scene::plain_text(
                    PointPt::ZERO,
                    TextAnchor::Middle,
                    line,
                    font,
                    theme.foreground(),
                )
            })
            .collect();
        let caption_width = caption.iter().map(|t| t.bounds.width()).fold(0., f64::max);
        if options
            .cell_width_pt
            .is_some_and(|w| w < caption_width + 2. * pad)
        {
            return Err(invalid(
                "fixed cell width cannot accommodate its caption and padding",
            ));
        }
        let caption_space = if caption.is_empty() {
            0.
        } else {
            line_height * caption.len() as f64 + options.caption_gap_pt
        };
        auto_width = auto_width.max(scene.width_pt.max(caption_width) + 2. * pad);
        auto_height = auto_height.max(scene.height_pt + caption_space + 2. * pad);
        tiles.push(Tile {
            participant: Participant { scene, atom_offset },
            caption,
            caption_space,
        });
        atom_offset += cell.molecule.atom_count();
    }

    let width = options.cell_width_pt.unwrap_or(auto_width);
    let height = options.cell_height_pt.unwrap_or(auto_height);
    let cols = options.columns.min(cells.len());
    let rows = cells.len().div_ceil(cols.max(1));
    let extent = |count: usize, size: f64| {
        size * count as f64 + options.gutter_pt * count.saturating_sub(1) as f64
    };
    let outer = options.depict.padding_pt;
    let width_pt = extent(cols, width) + 2. * outer;
    let height_pt = extent(rows, height) + 2. * outer;
    if !width_pt.is_finite() || !height_pt.is_finite() {
        return Err(invalid("grid exceeds the finite point coordinate range"));
    }

    let mut drawing = CompositeDrawing::default();
    for (i, mut tile) in tiles.into_iter().enumerate() {
        let col = (i % cols) as f64;
        let row = (i / cols) as f64;
        let x = outer + col * width + col * options.gutter_pt;
        let y = outer + row * height + row * options.gutter_pt;
        let molecule_area_width = width - 2. * pad;
        let molecule_area_height = height - 2. * pad - tile.caption_space;
        if molecule_area_width <= 0. || molecule_area_height <= 0. {
            return Err(invalid(
                "grid padding and caption leave no room for the molecule",
            ));
        }
        if options.show_cell_borders {
            let color = options.border_color.unwrap_or(match theme {
                DepictTheme::Light => ColorRgba::rgb(216, 222, 233),
                _ => ColorRgba::rgb(67, 76, 94),
            });
            drawing.primitives[SceneLayer::Highlights as usize].push(ScenePrimitive::Rect {
                origin: PointPt::new(x + 0.25, y + 0.25),
                width_pt: (width - 0.5).max(0.),
                height_pt: (height - 0.5).max(0.),
                corner_radius_pt: 2.,
                fill: None,
                stroke: Some(StrokeStyle {
                    color,
                    width_pt: 0.5,
                    dash: None,
                }),
            });
        }
        if options.cell_width_pt.is_some() || options.cell_height_pt.is_some() {
            fit(
                &mut tile.participant.scene,
                molecule_area_width,
                molecule_area_height,
            );
        }
        let left = x + (width - tile.participant.scene.width_pt) * 0.5;
        drawing.place(tile.participant, left, y + pad + molecule_area_height * 0.5);
        for (line, text) in tile.caption.into_iter().enumerate() {
            let baseline = y
                + pad
                + molecule_area_height
                + options.caption_gap_pt
                + line_height * line as f64
                + font.size_pt;
            let mut primitive = ScenePrimitive::Text(text);
            primitive.translate(Vec2Pt::new(x + width * 0.5, baseline));
            drawing.primitives[SceneLayer::Badges as usize].push(primitive);
        }
    }
    let offset = Vec2Pt::new(outer, outer);
    let content_bounds_pt = drawing
        .primitives
        .iter()
        .flatten()
        .filter_map(ScenePrimitive::paint_bounds)
        .reduce(RectPt::union)
        .map(|rect| RectPt::from_points(rect.min - offset, rect.max - offset))
        .unwrap_or_default();
    Ok(VectorScene {
        width_pt,
        height_pt,
        content_bounds_pt,
        origin_offset_pt: offset,
        background: theme.background(),
        atom_label_boxes: drawing.boxes,
        layers: ordered_layers(drawing.primitives),
    })
}

pub fn render_grid_svg(cells: &[GridCell<'_>], options: &GridOptions) -> ChemResult<String> {
    Ok(render_scene_to_svg(&render_grid_scene(cells, options)?))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{AlertCatalogKind, SmartsPattern, StylePreset, preset_style};

    #[test]
    fn empty_and_partial_rows_use_only_occupied_columns() -> ChemResult<()> {
        let m = Molecule::from_smiles("CO")?;
        let o = GridOptions {
            cell_width_pt: Some(60.),
            cell_height_pt: Some(50.),
            show_cell_borders: true,
            ..Default::default()
        };
        let empty = render_grid_scene(&[], &o)?;
        assert_eq!((empty.width_pt, empty.height_pt), (12., 12.));
        assert!(empty.layers.iter().all(|(_, p)| p.is_empty()));
        for (count, w, h) in [(1, 72., 62.), (2, 140., 62.), (5, 276., 120.)] {
            let scene = render_grid_scene(&vec![GridCell::new(&m); count], &o)?;
            assert_eq!((scene.width_pt, scene.height_pt), (w, h));
            assert_eq!(scene.layers[0].1.len(), count);
            assert_eq!(scene.atom_label_boxes.len(), count);
            for i in 0..count {
                let bounds = scene.atom_label_boxes[&(2 * i + 1)];
                assert!(bounds.min.x >= 12. + (i % 4) as f64 * 68.);
                assert!(bounds.min.y >= 12. + (i / 4) as f64 * 58.);
            }
        }
        Ok(())
    }

    // FR-5.1.2.1: publication presets supply the caption and molecule styles.
    #[test]
    fn journal_captions_themes_and_overlays() -> ChemResult<()> {
        let m = Molecule::from_smiles("C/C=C/C")?;
        for (preset, theme, border) in [
            (
                StylePreset::Rsc,
                DepictTheme::Light,
                ColorRgba::rgb(216, 222, 233),
            ),
            (
                StylePreset::Wiley,
                DepictTheme::Dark,
                ColorRgba::rgb(67, 76, 94),
            ),
        ] {
            let o = GridOptions {
                show_cell_borders: true,
                depict: DepictOptions {
                    style: preset_style(preset).clone(),
                    theme,
                    show_stereo_labels: true,
                    show_atom_indices: true,
                    ..Default::default()
                },
                ..Default::default()
            };
            let cells = [GridCell::new(&m).with_caption("a long caption <&>\nsecond line")];
            let scene = render_grid_scene(&cells, &o)?;
            assert_eq!(scene.background, theme.background());
            assert!(
                matches!(scene.layers[0].1[0], ScenePrimitive::Rect { corner_radius_pt: 2., stroke:Some(StrokeStyle { color,width_pt:0.5,.. }), fill:None,.. } if color == border)
            );
            let badges: Vec<_> = scene.layers[4]
                .1
                .iter()
                .filter_map(|p| {
                    if let ScenePrimitive::Text(t) = p {
                        Some(t)
                    } else {
                        None
                    }
                })
                .collect();
            for label in ["(E)", "0", "1", "2", "3"] {
                assert!(badges.iter().any(|t| t.spans[0].text == label));
            }
            let caption = &badges[badges.len() - 2..];
            let font = &o.depict.style.caption_font;
            for t in caption {
                assert_eq!(t.anchor, TextAnchor::Middle);
                assert_eq!(t.origin.x, scene.width_pt / 2.);
                assert_eq!(t.spans[0].font_size_pt, font.size_pt);
                assert_eq!(t.spans[0].font_family, font.family);
                assert_eq!(t.spans[0].color, theme.foreground());
            }
            assert!((caption[1].origin.y - caption[0].origin.y - font.size_pt * 1.25).abs() < 1e-9);
            assert!(render_grid_svg(&cells, &o)?.contains("&lt;&amp;&gt;"));
        }
        Ok(())
    }

    #[test]
    fn cell_highlights_from_matches_and_alerts_override_base() -> ChemResult<()> {
        let m = Molecule::from_smiles("O=CC.CC=O")?;
        let matches = SmartsPattern::parse("C=O")?.find_matches(&m, &Default::default());
        let red = ColorRgba::rgb(255, 0, 0);
        let blue = ColorRgba::rgb(0, 0, 255);
        let h = HighlightSpec::from_substructure_matches(&matches, red);
        assert_eq!((h.atoms.len(), h.bonds.len()), (4, 2));
        assert_eq!(
            HighlightSpec::from_substructure_match(&matches[0], red)
                .with_substructure_matches(&matches[1..], red),
            h
        );
        let alerts = m
            .screen_alerts(&[AlertCatalogKind::Brenk])
            .to_highlight_spec(blue);
        assert!(!alerts.is_empty());
        let cells = [
            GridCell::new(&m),
            GridCell::new(&m).with_highlights(alerts.clone()),
            GridCell::new(&m).with_highlights(HighlightSpec::default()),
        ];
        let options = GridOptions {
            depict: DepictOptions {
                highlights: h,
                ..Default::default()
            },
            ..Default::default()
        };
        let svg = render_grid_svg(&cells, &options)?;
        assert_eq!(svg.matches("#ff0000").count(), 6);
        assert_eq!(
            svg.matches("#0000ff").count(),
            alerts.atoms.len() + alerts.bonds.len()
        );
        Ok(())
    }

    #[test]
    fn fixed_cell_scales_geometry_strokes_and_label_bounds_together() -> ChemResult<()> {
        let m = Molecule::from_smiles("CCCCCCCCCCO")?;
        let o = GridOptions {
            cell_width_pt: Some(40.),
            cell_height_pt: Some(60.),
            ..Default::default()
        };
        let grid = render_grid_scene(&[GridCell::new(&m).with_caption("fit")], &o)?;
        let original = m.to_scene(&DepictOptions {
            padding_pt: 0.,
            ..Default::default()
        })?;
        let scale = 28. / original.width_pt;
        assert!(scale < 1.);
        for (layer, items) in &original.layers {
            for (p, q) in items.iter().zip(&grid.layers[*layer as usize].1) {
                let a = p.paint_bounds().unwrap();
                let b = q.paint_bounds().unwrap();
                assert!((b.width() - a.width() * scale).abs() < 1e-9);
                assert!((b.height() - a.height() * scale).abs() < 1e-9);
                assert!(b.min.x >= 12. - 1e-9 && b.max.x <= 40. + 1e-9);
            }
        }
        assert!(
            (grid.atom_label_boxes[&10].width() - original.atom_label_boxes[&10].width() * scale)
                .abs()
                < 1e-9
        );
        Ok(())
    }

    #[test]
    fn invalid_options_precede_empty_layout_and_cell_highlights_are_checked() -> ChemResult<()> {
        for o in [
            GridOptions {
                columns: 0,
                ..Default::default()
            },
            GridOptions {
                cell_padding_pt: -1.,
                ..Default::default()
            },
            GridOptions {
                cell_width_pt: Some(f64::INFINITY),
                ..Default::default()
            },
            GridOptions {
                caption_gap_pt: f64::NAN,
                ..Default::default()
            },
        ] {
            assert!(matches!(
                render_grid_scene(&[], &o),
                Err(ChemError::ValidationFailed { .. })
            ));
        }
        let m = Molecule::from_smiles("O")?;
        let cell = GridCell::new(&m)
            .with_highlights(HighlightSpec::from_atoms([1], ColorRgba::rgb(1, 2, 3)));
        assert!(matches!(
            render_grid_scene(&[cell], &Default::default()),
            Err(ChemError::InvalidAtomIndex { index: 1, .. })
        ));
        Ok(())
    }
}

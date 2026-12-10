use super::alerts::Catalog;
use crate::{Result, input::Structure, output::Format};
use clap::{Args, ValueEnum};
use molblin::{
    ColorRgba, DepictOptions, DepictTheme, GridCell, GridOptions, HighlightSpec, Molecule,
    PngOptions, SmartsPattern, StylePreset, VectorScene,
};

#[derive(Clone, Copy, ValueEnum)]
pub enum Style {
    Acs,
    Rsc,
    Wiley,
    Nature,
}
#[derive(Clone, Copy, ValueEnum)]
pub enum Theme {
    Light,
    Dark,
}
#[derive(Args)]
pub struct Depict {
    pub inputs: Vec<String>,
    #[arg(long, conflicts_with = "grid")]
    pub reaction: bool,
    #[arg(long, default_value = "acs")]
    pub style: Style,
    #[arg(long, default_value = "light")]
    pub theme: Theme,
    #[arg(long)]
    pub highlight_smarts: Option<String>,
    #[arg(long)]
    pub highlight_alerts: Option<Catalog>,
    #[arg(long)]
    pub cip: bool,
    #[arg(long)]
    pub atom_indices: bool,
    #[arg(long, default_value = "300")]
    pub dpi: u32,
    /// Output width in pixels.
    #[arg(long)]
    pub width: Option<u32>,
    /// Output height in pixels.
    #[arg(long)]
    pub height: Option<u32>,
    #[arg(long)]
    pub transparent: bool,
    #[arg(long)]
    pub grid: bool,
    #[arg(long, default_value = "4")]
    pub cols: usize,
    #[arg(long)]
    pub cell_width: Option<f64>,
    #[arg(long)]
    pub cell_height: Option<f64>,
    #[arg(long)]
    pub borders: bool,
}
pub struct Canvas {
    options: GridOptions,
    png: PngOptions,
    pattern: Option<SmartsPattern>,
    cells: Vec<(Molecule, Option<String>, HighlightSpec)>,
    single: Option<VectorScene>,
}
impl Canvas {
    pub fn new(args: &Depict) -> Result<Self> {
        let style = match args.style {
            Style::Acs => StylePreset::AcsDocument1996,
            Style::Rsc => StylePreset::Rsc,
            Style::Wiley => StylePreset::Wiley,
            Style::Nature => StylePreset::Nature,
        };
        let options = GridOptions {
            columns: args.cols,
            cell_width_pt: args.cell_width,
            cell_height_pt: args.cell_height,
            show_cell_borders: args.borders,
            depict: DepictOptions {
                style: style.style_sheet().clone(),
                theme: match args.theme {
                    Theme::Light => DepictTheme::Light,
                    Theme::Dark => DepictTheme::Dark,
                },
                show_stereo_labels: args.cip,
                show_atom_indices: args.atom_indices,
                ..Default::default()
            },
            ..Default::default()
        };
        options.validate()?;
        let png = PngOptions {
            dpi: args.dpi,
            width_px: args.width,
            height_px: args.height,
            transparent: args.transparent,
        };
        png.validate()?;
        Ok(Self {
            options,
            png,
            pattern: args
                .highlight_smarts
                .as_deref()
                .map(SmartsPattern::parse)
                .transpose()?,
            cells: vec![],
            single: None,
        })
    }
    fn highlights(&self, m: &Molecule, args: &Depict) -> HighlightSpec {
        let mut highlights = HighlightSpec::default();
        if let Some(c) = args.highlight_alerts {
            highlights = m
                .screen_alerts(&[c.into()])
                .to_highlight_spec(ColorRgba::rgb(255, 140, 60))
        }
        if let Some(q) = &self.pattern {
            highlights = highlights
                .with_substructure_matches(&q.find_unique_matches(m), ColorRgba::rgb(60, 180, 240))
        }
        highlights
    }
    pub fn has_single(&self) -> bool {
        self.single.is_some()
    }
    pub fn add(&mut self, s: Structure, id: Option<String>, args: &Depict) -> Result<()> {
        let mut opts = self.options.depict.clone();
        match s {
            Structure::Molecule(_) if args.reaction => return Err("expected a reaction".into()),
            Structure::Molecule(m) => {
                let highlights = self.highlights(&m, args);
                if args.grid {
                    let cell = GridCell {
                        molecule: &m,
                        caption: id.clone(),
                        highlights: Some(highlights.clone()),
                    };
                    // Isolate layout and caption-fit failures before committing
                    // the cell to the composite (including in strict mode).
                    molblin::render_grid_scene(&[cell], &self.options)?;
                    self.cells.push((m, id, highlights))
                } else {
                    opts.highlights = highlights;
                    self.single = Some(molblin::render_molecule_scene(&m, &opts)?)
                }
            }
            Structure::Reaction(_) if args.grid => {
                return Err("grid cells require molecules".into());
            }
            Structure::Reaction(r) => {
                let (mut atoms, mut bonds) = (0, 0);
                for m in r.reactants().iter().chain(r.agents()).chain(r.products()) {
                    let h = self.highlights(m, args);
                    opts.highlights
                        .atoms
                        .extend(h.atoms.into_iter().map(|(i, c)| (atoms + i, c)));
                    opts.highlights
                        .bonds
                        .extend(h.bonds.into_iter().map(|(i, c)| (bonds + i, c)));
                    atoms += m.atom_count();
                    bonds += m.bond_count();
                }
                self.single = Some(molblin::render_reaction_scene(&r, &opts)?);
            }
        }
        Ok(())
    }
    pub fn render(self, format: Format) -> Result<Option<Vec<u8>>> {
        let mut scene = if let Some(scene) = self.single {
            scene
        } else if !self.cells.is_empty() {
            let cells = self
                .cells
                .iter()
                .map(|(m, id, h)| GridCell {
                    molecule: m,
                    caption: id.clone(),
                    highlights: Some(h.clone()),
                })
                .collect::<Vec<_>>();
            molblin::render_grid_scene(&cells, &self.options)?
        } else {
            return Ok(None);
        };
        if self.png.transparent {
            scene.background = None
        }
        Ok(Some(if format == Format::Png {
            molblin::render_scene_to_png(&scene, &self.png)?
        } else {
            let mut svg = molblin::render_scene_to_svg(&scene);
            if self.png.width_px.is_some() || self.png.height_px.is_some() {
                // Keep the physical viewBox. Only the root viewport changes.
                let ratio = scene.width_pt / scene.height_pt;
                let (w, h) = match (self.png.width_px, self.png.height_px) {
                    (Some(w), Some(h)) => (f64::from(w), f64::from(h)),
                    (Some(w), None) => (f64::from(w), f64::from(w) / ratio),
                    (None, Some(h)) => (f64::from(h) * ratio, f64::from(h)),
                    _ => unreachable!(),
                };
                let start = svg.find(" width=").ok_or("missing SVG width")?;
                let end = svg.find(" viewBox=").ok_or("missing SVG viewBox")?;
                svg.replace_range(start..end, &format!(" width=\"{w}px\" height=\"{h}px\""));
            }
            svg.into_bytes()
        }))
    }
}

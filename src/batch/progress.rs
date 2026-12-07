use indicatif::{ProgressBar, ProgressStyle, style::TemplateError};
use std::time::Duration;

pub(super) struct Progress {
    display: ProgressBar,
    stage_style: ProgressStyle,
    file_style: ProgressStyle,
}

impl Progress {
    pub(super) fn new() -> Result<Self, TemplateError> {
        let display = ProgressBar::new_spinner();
        if !display.is_hidden() {
            display.enable_steady_tick(Duration::from_millis(120));
        }
        Ok(Self {
            display,
            stage_style: ProgressStyle::with_template("{spinner:.cyan} {msg} {elapsed_precise}")?,
            file_style: ProgressStyle::with_template(
                "{spinner:.cyan} {msg} [{bar:24.cyan/blue}] {pos}/{len} files {elapsed_precise}",
            )?,
        })
    }

    pub(super) fn stage(&self, label: &'static str) {
        self.display.set_style(self.stage_style.clone());
        self.display.set_message(label);
        self.display.force_draw();
    }

    pub(super) fn files(&self, label: &'static str, total: usize) {
        self.display.set_length(total as u64);
        self.display.set_position(0);
        self.display.set_message(label);
        self.display.set_style(self.file_style.clone());
        self.display.force_draw();
    }

    pub(super) fn file_completed(&self) {
        self.display.inc(1);
        if Some(self.display.position()) == self.display.length() {
            self.display.force_draw();
        }
    }

    pub(super) fn finish(self) {
        self.display.finish_with_message("Batch complete");
    }
}

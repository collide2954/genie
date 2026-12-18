use genie_formats::fields;
use genie_render::menu as shared;
use iced::Element;
use iced::widget::Column;

use crate::menu;
use crate::track::{Change, Grouping, tag};

use super::{Choice, Genie, Message};

impl Genie {
    pub(super) fn choose_field(&mut self, choice: Choice) {
        self.close_menus();
        self.field_draft = fields::number(&choice.item).map(|_| choice.item.clone());
        self.field = Some(choice);
    }

    pub(super) fn field_menu(&self) -> Option<Element<'_, Message>> {
        let picked = self.field.as_ref()?;
        let session = self.session.as_ref()?;
        let track = session
            .tracks
            .iter()
            .find(|track| track.id == picked.track)?;
        let id = picked.track;
        let items = if picked.sample {
            shared::sample_field(&picked.label, &track.choice)
        } else {
            let features = track.source.has_features();
            let named_by = track.filter.label.as_deref();
            shared::field(&picked.label, &picked.item, features, named_by)
        };
        let mut height = shared::height(&items);
        let draft = self.field_draft.as_deref();
        let mut content = Column::new().spacing(shared::GAP).extend(
            items
                .into_iter()
                .map(|item| menu::element(id, item, menu::link, draft)),
        );
        let reads = !picked.sample && track.source.has_reads();
        if let Some(name) = tag(&picked.label).filter(|_| reads) {
            let options = track.options;
            let group = Message::TrackChanged(id, Change::Group(Grouping::Tag(name)));
            let color = Message::TrackChanged(id, Change::Color(name));
            content = content
                .push(menu::separator())
                .push(menu::link(
                    "Group by this tag".to_owned(),
                    group,
                    options.group == Grouping::Tag(name),
                ))
                .push(menu::link(
                    "Color by this tag".to_owned(),
                    color,
                    options.color == Some(name),
                ));
            height += shared::SEPARATOR_HEIGHT + 2.0 * shared::LINK_HEIGHT;
        }
        Some(menu::sized(
            content,
            picked.at,
            self.window,
            (shared::FIELD_WIDTH, height),
        ))
    }
}

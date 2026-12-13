"""!/bin/python3
mock_discord_guild.py The purpose of this program is to support integration testing for Vyrtuous.

Copyright (C) 2026  https://github.com/brandongrahamcobb/Vyrtuous.git

This program is free software: you can redistribute it and/or modify
it under the terms of the GNU Affero General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU Affero General Public License for more details.

You should have received a copy of the GNU Affero General Public License
along with this program.  If not, see <https://www.gnu.org/licenses/>.
"""

import discord
from unittest.mock import Mock

from vyrtuous.tests.integration.mock_discord_bot import MockBot
from vyrtuous.tests.integration.mock_discord_state import MockState

GUILD_NAME = "Guild Name"
GUILD_DATA = {
    "id": None,
    "name": GUILD_NAME,
    "icon": None,
    "splash": None,
    "discovery_splash": None,
    "owner_id": 154749533429956608,
    "region": None,
    "afk_channel_id": None,
    "afk_timeout": 300,
    "widget_enabled": False,
    "widget_channel_id": None,
    "verification_level": 0,
    "default_message_notifications": 0,
    "explicit_content_filter": 0,
    "roles": [],
    "emojis": [],
    "features": [],
    "mfa_level": 0,
    "application_id": None,
    "system_channel_id": None,
    "system_channel_flags": 0,
    "rules_channel_id": None,
    "joined_at": "2025-01-01T00:00:00.000000+00:00",
    "large": False,
    "member_count": 0,
    "voice_states": {},
    "members": {},
    "channels": [],
    "presences": {},
    "max_presences": None,
    "max_members": None,
    "vanity_url_code": None,
    "description": None,
    "banner": None,
    "premium_tier": 0,
    "premium_subscription_count": 0,
    "preferred_locale": "en-US",
    "public_updates_channel_id": None,
    "max_video_channel_users": 25,
    "approximate_member_count": None,
    "approximate_presence_count": None,
    "nsfw_level": 0,
}


class MockGuild(discord.Guild):
    def __init__(
        self, bot: MockBot, channels, members, roles, state: MockState, **overrides
    ):
        data = GUILD_DATA.copy()
        data.update(overrides)
        super().__init__(data=data, state=state)
        self._channels = channels
        self._members = members
        self._voice_channels = {}
        self._roles = roles

    def get_channel(self, channel_snowflake):
        return self._channels.get(channel_snowflake, None)

    def get_member(self, member_snowflake):
        return self._members.get(member_snowflake, None)

    async def fetch_member(self, user_id: int, /) -> discord.Member:
        member = self._members.get(user_id)
        if member is None:
            raise discord.NotFound(response=Mock(status=404, reason='Not Found'), message='Unknown Member')
        return member

    def get_role(self, role_snowflake):
        return self._roles.get(role_snowflake, None)

    @property
    def channels(self):
        return list(self._channels.values())

    @property
    def voice_channels(self):
        return list(self._voice_channels.values())

    @property
    def members(self):
        return list(self._members.values())

    @property
    def roles(self):
        return list(self._roles.values())

    async def query_members(
        self,
        argument=None,
        *,
        limit=1,
        user_ids=None,
        cache=True,
        presences=None,
        **kwargs,
    ):
        if user_ids:
            return [self._members[uid] for uid in user_ids if uid in self._members]
        if argument:
            return [m for m in self._members.values() if m.name == argument][:limit]
        all_members = list(self._members.values())
        return all_members[:limit]

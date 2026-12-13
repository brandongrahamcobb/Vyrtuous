"""!/bin/python3
registry.py The purpose of this program is to provide the registry for cached models.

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

import asyncio
import time
from collections import defaultdict
from dataclasses import dataclass, field
from datetime import datetime, timedelta, timezone
from typing import Self, Type, TypeVar, Union, cast

import discord
from cachetools import TTLCache

from vyrtuous.cache.permissions import PermissionGroup, PermissionNode

T = TypeVar("T")


class Registry:
    def __init__(self) -> None:
        self._services: dict[type, object] = {}

    def register(self, service: Union[object, tuple[object, ...]]) -> Self:
        if isinstance(service, tuple):
            for s in service:
                self._services[type(s)] = s
        else:
            self._services[type(service)] = service
        return self

    def get(self, t: Type[T]) -> T:
        return cast(T, self._services.get(t))


@dataclass
class MemberState:
    active: dict[int, tuple[str, datetime]] = field(default_factory=dict)
    automuted: dict[int, set[int]] = field(default_factory=lambda: defaultdict(set))
    flagged: dict[int, dict[int, dict[int, str]]] = field(
        default_factory=lambda: defaultdict(dict)
    )
    vegan: defaultdict[int, dict[int, tuple[datetime, str]]] = field(
        default_factory=lambda: defaultdict(dict)
    )
    invincible: defaultdict[int, set[int]] = field(
        default_factory=lambda: defaultdict(set)
    )
    cached: dict[int, tuple[int, discord.Member]] = field(default_factory=dict)

    async def get_or_fetch_and_cache(self, guild: discord.Guild, member_snowflake: int):
        member = guild.get_member(member_snowflake)
        if member is not None:
            return member
        cached = self.cached.get(member_snowflake)
        if cached is not None and cached[0] == guild.id:
            return cached[1]
        try:
            member = await guild.fetch_member(member_snowflake)
        except discord.NotFound:
            return None
        except discord.HTTPException:
            raise
        self.cached[member_snowflake] = (guild.id, member)
        return member

    async def fetch_and_update_cache(self, guild: discord.Guild, member_snowflake: int):
        try:
            member = await guild.fetch_member(member_snowflake)
        except discord.NotFound:
            return None
        except discord.HTTPException:
            raise
        self.cached[member_snowflake] = (guild.id, member)
        return member

@dataclass
class ChannelState:
    joined_at: dict[tuple[int, int, int], float] = field(default_factory=dict)
    join_log: defaultdict[tuple[int, int, int], list[float]] = field(
        default_factory=lambda: defaultdict(list)
    )
    video: set[int] = field(default_factory=set)

    def should_notify(
        self,
        channel_snowflake: int,
        guild_snowflake: int,
        member_snowflake: int,
        timeout: float,
    ) -> bool:
        key = (channel_snowflake, guild_snowflake, member_snowflake)
        now = time.time()
        self.join_log[key] = [t for t in self.join_log[key] if now - t < timeout]
        return len(self.join_log[key]) < 1

    def record(
        self, channel_snowflake: int, guild_snowflake: int, member_snowflake: int
    ) -> None:
        self.join_log[(channel_snowflake, guild_snowflake, member_snowflake)].append(
            time.time()
        )


@dataclass
class MessageHistoryState:
    cache: TTLCache = field(
        default_factory=lambda: TTLCache(maxsize=500, ttl=8 * 60 * 60)
    )
    reporters: defaultdict[int, set[int]] = field(
        default_factory=lambda: defaultdict(set)
    )


@dataclass
class VideoChannelState:
    tasks: dict[tuple[int, int], asyncio.Task] = field(default_factory=dict)
    cooldowns: dict[int, datetime] = field(default_factory=dict)

    def schedule(self, member: discord.Member, delay: int, coro) -> None:
        key = (member.guild.id, member.id)
        self.cancel(key)
        self.tasks[key] = asyncio.create_task(coro)

    def cancel(self, key: tuple[int, int]) -> None:
        task = self.tasks.pop(key, None)
        if task:
            task.cancel()

    def is_on_cooldown(self, member_id: int, cooldown: timedelta) -> bool:
        last = self.cooldowns.get(member_id)
        return last is not None and datetime.now(timezone.utc) - last < cooldown

    def set_cooldown(self, member_id: int) -> None:
        self.cooldowns[member_id] = datetime.now(timezone.utc)


@dataclass
class SystemResourcesState:
    cpu_seconds: list[float] = field(default_factory=list)
    rx_bytes: list[int] = field(default_factory=list)
    tx_bytes: list[int] = field(default_factory=list)


@dataclass
class PermissionState:
    root: PermissionNode | None = None
    nodes: dict[str, PermissionNode] = field(default_factory=dict)
    groups: dict[str, PermissionGroup] = field(default_factory=dict)

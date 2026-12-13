"""!/bin/python3
vegan_service.py The purpose of this program is to service the vegans.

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

from vyrtuous.bot.discord_bot import DiscordBot
from vyrtuous.cache.registry import ChannelState, MemberState
from vyrtuous.db.database_factory import DatabaseFactory
from vyrtuous.db.vegan import Vegan
from vyrtuous.models.duration import DurationBuilder
from vyrtuous.utils.errors.error import GuildNotFound, MemberNotFound, RoleNotFound

MODEL = Vegan


async def is_vegan(guild_snowflake: int, member_snowflake: int) -> bool:
    bot: DiscordBot = DiscordBot.get_instance()
    guild = bot.get_guild(guild_snowflake)
    if guild is None:
        raise GuildNotFound(str(guild_snowflake))
    member = await bot.registry.get(MemberState).get_or_fetch_and_cache(guild=guild, member_snowflake=member_snowflake)
    if member is None:
        raise MemberNotFound(str(member_snowflake))
    for role in member.roles:
        if role.name == "Vegan":
            return True
    else:
        return False


async def toggle_vegan(
    guild_snowflake: int, member_snowflake: int, notes: str
) -> discord.Embed:
    bot: DiscordBot = DiscordBot.get_instance()
    database_factory: DatabaseFactory = DatabaseFactory(MODEL)
    vegan = await database_factory.select(
        guild_snowflake=guild_snowflake,
        member_snowflake=member_snowflake,
        singular=True,
    )
    if vegan:
        await database_factory.delete(
            guild_snowflake=guild_snowflake,
            member_snowflake=member_snowflake,
        )
        embed = await build_not_recent_vegan_embed(
            guild_snowflake=guild_snowflake,
            member_snowflake=member_snowflake,
        )
        original_set = bot.registry.get(MemberState).vegan
        del original_set[guild_snowflake][member_snowflake]
        return embed
    else:
        vegan = MODEL(
            guild_snowflake=guild_snowflake,
            member_snowflake=member_snowflake,
            notes=notes,
        )
        await database_factory.create(vegan)
        vegan = await database_factory.select(
            guild_snowflake=guild_snowflake,
            member_snowflake=member_snowflake,
            singular=True,
        )
        embed = await build_vegan_embed(
            guild_snowflake=guild_snowflake,
            member_snowflake=member_snowflake,
            notes=notes,
        )
        original_set = bot.registry.get(MemberState).vegan
        original_set[guild_snowflake].setdefault(
            member_snowflake, (vegan.created_at, notes)
        )
        return embed


async def build_vegan_embed(
    guild_snowflake: int, member_snowflake: int, notes: str
) -> discord.Embed:
    bot: DiscordBot = DiscordBot.get_instance()
    guild = bot.get_guild(guild_snowflake)
    if guild is None:
        raise GuildNotFound(str(guild_snowflake))
    member = await bot.registry.get(MemberState).fetch_and_update_cache(guild=guild, member_snowflake=member_snowflake)
    if member is not None:
        display_name = member.display_name
        member_str = member.mention
    else:
        simplified_member = bot.registry.get(MemberState).active.get(member_snowflake)
        if not simplified_member:
            raise MemberNotFound(str(member_snowflake))
        display_name = simplified_member[0]
        member_str = display_name
    embed = discord.Embed(
        title=f"\U0001f525\U0001f525 {display_name} "
        f"is going Vegan!!!\U0001f525\U0001f525",
        description=(f"**User:** {member_str}\n**Notes:** {notes}\n"),
        color=discord.Color.blue(),
    )
    if member:
        embed.set_thumbnail(url=member.display_avatar.url)
    return embed


async def build_not_recent_vegan_embed(guild_snowflake: int, member_snowflake: int):
    bot: DiscordBot = DiscordBot.get_instance()
    guild = bot.get_guild(guild_snowflake)
    if guild is None:
        raise GuildNotFound(str(guild_snowflake))
    member = await bot.registry.get(MemberState).fetch_and_update_cache(guild=guild, member_snowflake=member_snowflake)
    if member is not None:
        display_name = member.display_name
        member_str = member.mention
    else:
        simplified_member = bot.registry.get(MemberState).active.get(member_snowflake)
        if not simplified_member:
            raise MemberNotFound(str(member_snowflake))
        display_name = simplified_member[0]
        member_str = display_name
    embed = discord.Embed(
        title=f"{display_name} is no longer a recent Vegan",
        description=(f"**User:** {member_str}\n"),
        color=discord.Color.yellow(),
    )
    if member:
        embed.set_thumbnail(url=member.display_avatar.url)
    return embed


async def notify(
    channel: discord.channel.VocalGuildChannel, member: discord.Member
) -> None:
    bot: DiscordBot = DiscordBot.get_instance()
    duration_builder: DurationBuilder = DurationBuilder()
    vegans = bot.registry.get(MemberState).vegan
    for vegan_member_snowflake, vegan_data in vegans[channel.guild.id].items():
        if "Vegan" in channel.name and vegan_member_snowflake == member.id:
            if bot.registry.get(ChannelState).should_notify(
                channel_snowflake=channel.id,
                guild_snowflake=channel.guild.id,
                member_snowflake=member.id,
                timeout=900.0,
            ):
                embed = discord.Embed(
                    title=f"\U0001f331\U0001f331 {member.display_name} is a recent Vegan\U0001f331\U0001f331",
                    description=f"**Notes:** {vegan_data[1]}\n**Timestamp:** {duration_builder.from_timestamp(vegan_data[0]).to_unix_ts()}",
                    color=discord.Color.green(),
                )
                embed.set_thumbnail(url=member.display_avatar.url)
                await channel.send(embed=embed)
            bot.registry.get(ChannelState).record(
                channel_snowflake=channel.id,
                guild_snowflake=channel.guild.id,
                member_snowflake=member.id,
            )


async def populate() -> None:
    bot: DiscordBot = DiscordBot.get_instance()
    database_factory: DatabaseFactory = DatabaseFactory(MODEL)
    original_set = bot.registry.get(MemberState).vegan
    vegans = await database_factory.select(singular=False)
    for vegan in vegans:
        original_set[vegan.guild_snowflake].setdefault(
            vegan.member_snowflake,
            (vegan.created_at, vegan.notes),
        )


async def get_vegan_roles(
    guild_snowflake: int,
) -> set[int]:
    role_snowflakes = set()
    bot: DiscordBot = DiscordBot.get_instance()
    guild = bot.get_guild(guild_snowflake)
    if guild is None:
        raise GuildNotFound(str(guild_snowflake))
    for role in guild.roles:
        if role.name == "Vegan":
            role_snowflakes.add(role.id)
    return role_snowflakes


async def disable_recent_vegan(
    guild_snowflake: int,
    member_snowflake: int,
):
    bot: DiscordBot = DiscordBot.get_instance()
    database_factory: DatabaseFactory = DatabaseFactory(Vegan)
    vegan = await database_factory.select(
        guild_snowflake=guild_snowflake,
        member_snowflake=member_snowflake,
        singular=True,
    )
    if vegan:
        await database_factory.delete(
            guild_snowflake=guild_snowflake,
            member_snowflake=member_snowflake,
        )
        bot.logger.debug(
            "Removed a member from the recent vegan table due to Vegan role enrolement."
        )

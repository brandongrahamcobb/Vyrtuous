"""!/bin/python3
list_heroes.py The purpose of this program is to list heroes.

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
from vyrtuous.cache.registry import MemberState
from vyrtuous.listing import list_service
from vyrtuous.utils.messaging import emojis


def build_dictionary(
    guild_snowflake: int, obj
) -> dict[int, dict[str, dict[int, bool]]]:
    bot: DiscordBot = DiscordBot.get_instance()
    dictionary: dict[int, dict[str, dict[int, bool]]] = {}
    if isinstance(obj, discord.Member):
        heroes = bot.registry.get(MemberState).invincible.get(guild_snowflake, set())
    elif isinstance(obj, discord.Guild):
        heroes = bot.registry.get(MemberState).invincible.get(obj.id, set())
        guild_snowflake = obj.id
    else:
        heroes = bot.registry.get(MemberState).invincible.get(guild_snowflake, set())
    dictionary.setdefault(guild_snowflake, {"members": {}})
    for member_snowflake in heroes:
        dictionary[guild_snowflake]["members"][member_snowflake] = True
    return dictionary


async def build_pages(guild_snowflake: int, obj) -> str | list[discord.Embed]:
    bot: DiscordBot = DiscordBot.get_instance()
    guild = bot.get_guild(guild_snowflake)
    if guild is None:
        return "No heroes found."
    lines: list[str] = []
    pages: list[discord.Embed] = []

    obj_name = guild.name
    if not isinstance(obj, int):
        obj_name = obj.name
    else:
        simplified_member = bot.registry.get(MemberState).active.get(obj, None)
        if simplified_member:
            obj_name = simplified_member[0]
        else:
            return "This command must target a valid member."

    title = f"{emojis.get_random_emoji()} Heroes for {obj_name}"

    dictionary = build_dictionary(guild_snowflake=guild_snowflake, obj=obj)
    processed_dictionary: list_service.HeroDictionary = (
        await list_service.process_dictionary(
            cls=list_service.HeroDictionary, dictionary=dictionary
        )
    )

    if isinstance(obj, (discord.Guild, discord.abc.GuildChannel)):
        hero_n = sum(
            len(guild_data.get("members", {}))
            for guild_data in processed_dictionary.data.values()
        )
        embed = discord.Embed(
            title=title,
            description=f"**Total active heroes:** {hero_n}",
            color=discord.Color.blue(),
        )
        return [embed] if hero_n else "No heroes found."

    for guild_snowflake, guild_data in processed_dictionary.data.items():
        hero_n = 0
        field_count = 0
        lines = []
        thumbnail_set = False
        guild = bot.get_guild(guild_snowflake)
        if guild is None:
            continue
        embed = discord.Embed(
            title=title, description=guild.name, color=discord.Color.blue()
        )
        for member_snowflake, _ in guild_data.get("members", {}).items():
            member = await bot.registry.get(MemberState).fetch_and_update_cache(guild=guild, member_snowflake=member_snowflake)
            if member:
                if not isinstance(obj, discord.Member):
                    lines.append(f"**User:** {member.display_name} {member.mention}")
                    field_count += 1
                elif not thumbnail_set:
                    embed.set_thumbnail(url=member.display_avatar.url)
                    thumbnail_set = True
            else:
                simplified_member = bot.registry.get(MemberState).active.get(
                    member_snowflake, None
                )
                if simplified_member:
                    display_name = simplified_member[0]
                    if obj != member_snowflake:
                        lines.append(f"**User:** {display_name} ({member_snowflake})")
                else:
                    continue
            hero_n += 1
            field_count += 1
            if field_count >= list_service.CHUNK_SIZE:
                embed.add_field(
                    name="Information", value="\n".join(lines), inline=False
                )
                embed = list_service.flush_page(embed, pages, title, guild.name)
                lines = []
                field_count = 0
        if lines:
            embed.add_field(name="Information", value="\n".join(lines), inline=False)
        original_description = embed.description or ""
        embed.description = f"**{original_description} ({hero_n})**"
        pages.append(embed)
    return pages

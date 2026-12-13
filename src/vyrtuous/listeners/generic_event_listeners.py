"""!/bin/python3
generic_event_listeners.py A discord.py cog containing generic event listeners for the Vyrtuous bot.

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
from datetime import datetime, timezone

import discord
from discord.ext import commands

from vyrtuous.aliases.alias_context import AliasContext
from vyrtuous.bot.discord_bot import DiscordBot
from vyrtuous.cache.registry import MemberState, PermissionState
from vyrtuous.db.alias import NotAlias
from vyrtuous.models.duration import DurationBuilder
from vyrtuous.permissions import permission_service
from vyrtuous.utils.errors.error import BadArgument, CheckFailure
from vyrtuous.utils.messaging.tick import Tick
from vyrtuous.utils.moderation import (
    ban_service,
    flag_service,
    text_mute_service,
    voice_mute_service,
)
from vyrtuous.utils.users import role_service


class GenericEventListeners(commands.Cog):
    def __init__(self, bot: DiscordBot):
        self._ready_done = False
        self.__bot = bot

    @commands.Cog.listener()
    async def on_message_edit(self, before, after) -> None:
        if after.author.bot:
            return
        if before.content != after.content:
            ctx = await self.__bot.get_context(after)
            if ctx.command:
                await self.__bot.invoke(ctx)
            else:
                await self.on_message(after)

    @commands.Cog.listener()
    async def on_message(self, message: discord.Message) -> discord.Message | None:
        if isinstance(message.channel, discord.VoiceChannel) or isinstance(
            message.channel, discord.StageChannel
        ):
            self.__bot.registry.get(MemberState).active[message.author.id] = (
                message.author.display_name,
                datetime.now(timezone.utc),
            )
        if (
            not message.guild
            or self.__bot.config["release_mode"]
            and self.__bot.user is not None
            and message.author.id == self.__bot.user.id
        ):
            return None
        if not isinstance(message.channel, discord.abc.GuildChannel):
            return None
        if not isinstance(message.author, discord.Member):
            return None
        await ban_service.is_banned_then_kick_and_reset_cooldown(
            channel=message.channel, member=message.author
        )
        await text_mute_service.is_text_muted_then_mute_and_reset_cooldown(
            channel=message.channel, message=message, member=message.author
        )
        if not message.content.startswith(self.__bot.config["discord_command_prefix"]):
            return None

        tick = Tick(bot=self.__bot, message=message)
        bot: DiscordBot = DiscordBot.get_instance()
        duration_builder: DurationBuilder = DurationBuilder()
        permission_state: PermissionState = bot.registry.get(PermissionState)
        try:
            alias_ctx = AliasContext(
                content=message.content,
                guild_snowflake=message.guild.id,
            )
            try:
                if not await alias_ctx.setup():
                    return None
            except NotAlias:
                return None
            invincible_members_in_guild = self.__bot.registry.get(
                MemberState
            ).invincible.get(message.guild.id)
            if invincible_members_in_guild is not None:
                if alias_ctx.member_snowflake in invincible_members_in_guild:
                    return None
            await permission_service.has_equal_or_lower_role(
                permission_state=permission_state,
                channel_snowflake=alias_ctx.channel_snowflake,
                guild_snowflake=alias_ctx.guild_snowflake,
                author_snowflake=message.author.id,
                member_snowflake=alias_ctx.member_snowflake,
            )
            match alias_ctx.category:
                case "ban":
                    await permission_service.has_permissions(
                        permission_state=permission_state,
                        channel_snowflake=alias_ctx.channel_snowflake,
                        guild_snowflake=alias_ctx.guild_snowflake,
                        member_snowflake=message.author.id,
                        requested=["command.moderation.ban"],
                    )
                    embed = await ban_service.enforce_or_undo(
                        alias_ctx=alias_ctx, message=message
                    )
                    await tick.end(success=embed)
                    date = datetime(2026, 9, 9, tzinfo=timezone.utc)
                    unix_ts = duration_builder.from_timestamp(date).to_unix_ts()
                    msg = await message.reply(
                        f"Aliases will be deprecated {unix_ts}. Please use /ban instead."
                    )
                    await asyncio.sleep(5)
                    await msg.delete()
                    return
                case "flag":
                    await permission_service.has_permissions(
                        permission_state=permission_state,
                        channel_snowflake=alias_ctx.channel_snowflake,
                        guild_snowflake=alias_ctx.guild_snowflake,
                        member_snowflake=message.author.id,
                        requested=["command.moderation.flag"],
                    )
                    embed = await flag_service.enforce_or_undo(
                        alias_ctx=alias_ctx, message=message
                    )
                    await tick.end(success=embed)
                    date = datetime(2026, 9, 9, tzinfo=timezone.utc)
                    unix_ts = duration_builder.from_timestamp(date).to_unix_ts()
                    msg = await message.reply(
                        f"Aliases will be deprecated {unix_ts}. Please use /flag instead."
                    )
                    await asyncio.sleep(5)
                    await msg.delete()
                    return
                case "role":
                    await permission_service.has_permissions(
                        permission_state=permission_state,
                        channel_snowflake=alias_ctx.channel_snowflake,
                        guild_snowflake=alias_ctx.guild_snowflake,
                        member_snowflake=message.author.id,
                        requested=["command.moderation.role"],
                    )
                    embed = await role_service.enforce_or_undo(
                        alias_ctx=alias_ctx, message=message
                    )
                    await tick.end(success=embed)
                    date = datetime(2026, 9, 9, tzinfo=timezone.utc)
                    unix_ts = duration_builder.from_timestamp(date).to_unix_ts()
                    msg = await message.reply(
                        f"Aliases will be deprecated {unix_ts}. Please use /role instead."
                    )
                    await asyncio.sleep(5)
                    await msg.delete()
                    return
                case "tmute":
                    await permission_service.has_permissions(
                        permission_state=permission_state,
                        channel_snowflake=alias_ctx.channel_snowflake,
                        guild_snowflake=alias_ctx.guild_snowflake,
                        member_snowflake=message.author.id,
                        requested=["command.moderation.text-mute"],
                    )
                    embed = await text_mute_service.enforce_or_undo(
                        alias_ctx=alias_ctx, message=message
                    )
                    await tick.end(success=embed)
                    date = datetime(2026, 9, 9, tzinfo=timezone.utc)
                    unix_ts = duration_builder.from_timestamp(date).to_unix_ts()
                    msg = await message.reply(
                        f"Aliases will be deprecated {unix_ts}. Please use /tmute instead."
                    )
                    await asyncio.sleep(5)
                    await msg.delete()
                case "vmute":
                    await permission_service.has_permissions(
                        permission_state=permission_state,
                        channel_snowflake=alias_ctx.channel_snowflake,
                        guild_snowflake=alias_ctx.guild_snowflake,
                        member_snowflake=message.author.id,
                        requested=["command.moderation.voice-mute"],
                    )
                    if await voice_mute_service.is_voice_muted(
                        guild_snowflake=alias_ctx.guild_snowflake,
                        member_snowflake=alias_ctx.member_snowflake,
                        targets=["server"],
                    ):
                        return None
                    embed = await voice_mute_service.enforce_or_undo(
                        alias_ctx=alias_ctx, message=message
                    )
                    await tick.end(success=embed)
                    date = datetime(2026, 9, 9, tzinfo=timezone.utc)
                    unix_ts = duration_builder.from_timestamp(date).to_unix_ts()
                    msg = await message.reply(
                        f"Aliases will be deprecated {unix_ts}. Please use /mute instead."
                    )
                    await asyncio.sleep(5)
                    await msg.delete()
                    return
        except (
            BadArgument,
            CheckFailure,
            commands.MissingRequiredArgument,
        ) as e:
            if isinstance(e, commands.MissingRequiredArgument):
                missing = e.param.name
                return await tick.end(error=f"Missing required argument: `{missing}`")
            else:
                import traceback

                traceback.print_exc()
                return await tick.end(error=str(e))
        return None

    @commands.Cog.listener()
    async def on_command_error(self, ctx, error) -> discord.Message | None:
        tick = Tick(bot=self.__bot, ctx=ctx)
        if isinstance(error, commands.BadArgument):
            self.__bot.logger.info(str(error))
            return await tick.end(error=str(error))
        elif isinstance(error, CheckFailure):
            self.__bot.logger.info(str(error))
            return await tick.end(error=str(error))
        elif isinstance(error, commands.CommandInvokeError):
            self.__bot.logger.info(str(error))
            return await tick.end(error="Incorrect command invocation.")
        elif isinstance(error, commands.MissingRequiredArgument):
            self.__bot.logger.info(str(error))
            missing = error.param.name
            return await tick.end(error=f"Missing required argument: `{missing}`")
        return None

    @commands.Cog.listener()
    async def on_ready(self) -> None:
        if getattr(self, "_ready_done", False):
            return
        self._ready_done = True
        method_names = [cmd.callback.__name__ for cmd in self.__bot.commands]
        self.__bot.logger.info(method_names)


async def setup(bot: DiscordBot):
    await bot.add_cog(GenericEventListeners(bot))
